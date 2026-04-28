package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame, Row}
import org.apache.spark.sql.functions._
import java.io.File
import scala.sys.process._

import pipeline.traits.UnifiedTool
import pipeline.config.AnnotateCNAConfig

object AnnotateCNA extends UnifiedTool[AnnotateCNAConfig] {

  case class AnnotatedCNVRecord(
      chrom: String,
      sample: String,
      start: Long,
      end: Long,
      major: Int,
      minor: Int,
      total: Int,
      purity: Double,
      genesInSegment: String,
      driverGenesInSegment: String,
      driverPositions: String
  )

  override def process(spark: SparkSession, config: AnnotateCNAConfig): Unit = {
    import spark.implicits._

    println("\n=== Annotating CNA Segments with Driver Genes ===")

    // Read CNA input file
    val inputDelimiter = if (config.inputCNAPath.endsWith(".tsv")) "\t" else ","
    val cnaSegments = spark.read
      .option("header", "true")
      .option("delimiter", inputDelimiter)
      .csv(config.inputCNAPath)

    // Load GTF reference
    val gtf = loadGTFReference(spark, config.gtfParquetPath)

    // Perform genomic join
    val segmentGeneOverlap = performGenomicJoin(cnaSegments, gtf)

    // Aggregate genes per segment
    val aggregated = aggregateGenesPerSegment(spark, segmentGeneOverlap)

    // Resolve driver genes
    val annotatedDf = resolveDriverGenes(spark, aggregated, config.driverGenes)

    println("=== Annotation Processing Complete ===")
    val tempDir = s"${config.outputFile}_temp"
    val finalPath = config.outputFile
    val outputDelimiter = if (config.outputFile.endsWith(".tsv")) "\t" else ","

    annotatedDf
      .coalesce(1)
      .write
      .mode("overwrite")
      .option("header", "true")
      .option("delimiter", outputDelimiter)
      .csv(tempDir)

    cleanupSparkOutput(tempDir, finalPath)
  }

  override def main(args: Array[String]): Unit = {

    val task = args(0)
    val config = buildConfig(args.drop(1))

    val spark = SparkSession
      .builder()
      .appName(s"AnnotateCNA-$task")
      .master("local[*]")
      .getOrCreate()

    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "preprocess"  => preprocess(spark, config)
        case "process"     => process(spark, config)
        case "postprocess" => postprocess(spark, config)
        case _             =>
          System.err.println(s"Unknown task: $task")
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"AnnotateCNA Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def cleanupSparkOutput(
      sparkOutputFolder: String,
      finalOutputFilePath: String
  ): Unit = {
    val sparkDir = new File(sparkOutputFolder)
    val partFileOption =
      sparkDir.listFiles().find(_.getName.startsWith("part-"))

    partFileOption match {
      case Some(partFile) =>
        val partFilePath = partFile.getAbsolutePath
        val moveCommand = Seq("mv", partFilePath, finalOutputFilePath)
        if (moveCommand.! != 0) {
          System.err.println(s"ERROR: mv command failed")
        }
        Seq("rm", "-rf", sparkOutputFolder).!
        println(s"File saved: $finalOutputFilePath")
      case None =>
        System.err.println(s"ERROR: No part file found in $sparkOutputFolder")
    }
  }

  private def loadGTFReference(
      spark: SparkSession,
      gtfParquetPath: String
  ): DataFrame = {
    import spark.implicits._

    spark.read
      .parquet(gtfParquetPath)
      .filter(col("feature") === "gene")
      .filter(!col("gene_name").startsWith("ENSG"))
      .select(
        col("chromosome"),
        col("start").as("gene_start"),
        col("end").as("gene_end"),
        col("gene_name")
      )
  }

  private def performGenomicJoin(
      cnaSegments: DataFrame,
      gtf: DataFrame
  ): DataFrame = {
    cnaSegments.join(
      gtf,
      cnaSegments("chrom") === gtf("chromosome") &&
        cnaSegments("start") <= gtf("gene_end") &&
        cnaSegments("end") >= gtf("gene_start"),
      "left"
    )
  }

  private def aggregateGenesPerSegment(
      spark: SparkSession,
      segmentGeneOverlap: DataFrame
  ): DataFrame = {
    import spark.implicits._

    segmentGeneOverlap
      .groupBy(
        $"chrom",
        $"sample",
        $"start",
        $"end",
        $"major",
        $"minor",
        $"total",
        $"purity"
      )
      .agg(
        collect_list($"gene_name").as("genes_list"),
        collect_list(
          struct(
            $"gene_name",
            $"gene_start",
            $"gene_end"
          )
        ).as("gene_details")
      )
  }

  private def resolveDriverGenes(
      spark: SparkSession,
      aggregated: DataFrame,
      driverGenes: Seq[String]
  ): DataFrame = {
    import spark.implicits._

    val driverGenesBroadcast = spark.sparkContext.broadcast(driverGenes.toSet)

    val resolveDriversUDF = udf { (genes: Seq[String], details: Seq[Row]) =>
      if (
        genes == null || genes.isEmpty || details == null || details.isEmpty
      ) {
        Map[String, Long]()
      } else {
        genes
          .zip(details)
          .filter { case (gene, _) =>
            driverGenesBroadcast.value.contains(gene)
          }
          .map { case (gene, detail) =>
            val gStart = detail.getAs[Long]("gene_start")
            val gEnd = detail.getAs[Long]("gene_end")
            val midpoint = (gStart + gEnd) / 2
            (gene, midpoint)
          }
          .toMap
      }
    }

    aggregated
      .withColumn(
        "driverPositions",
        resolveDriversUDF($"genes_list", $"gene_details")
      )
      .withColumn(
        "driverGenesInSegment",
        expr("map_keys(driverPositions)")
      )
      .select(
        $"chrom",
        $"sample",
        $"start",
        $"end",
        $"major",
        $"minor",
        $"total",
        $"purity",
        concat_ws("|", $"genes_list").as("genesInSegment"),
        concat_ws("|", $"driverGenesInSegment").as("driverGenesInSegment"),
        expr(
          """concat_ws(';', transform(map_entries(driverPositions), x -> concat(x.key, ':', x.value)))"""
        ).as("driverPositions")
      )
  }

  private def buildConfig(args: Array[String]): AnnotateCNAConfig = {
    val inputCNAPath = args(0)
    val outputFile = args(1)
    val gtfParquetPath = args(2)
    val driverGenesCsv = if (args.length > 3) args(3) else ""

    val driverGenes = if (driverGenesCsv.nonEmpty) {
      scala.io.Source
        .fromFile(driverGenesCsv)
        .getLines()
        .map(_.trim)
        .filter(_.nonEmpty)
        .toSeq
    } else {
      Seq(
        "BRAF",
        "NRAS",
        "NF1",
        "PTEN",
        "CDKN2A",
        "TP53",
        "KIT",
        "EGFR",
        "PDGFRA",
        "GNAQ",
        "GNA11",
        "CTNNB1",
        "MAP2K1"
      )
    }

    AnnotateCNAConfig(
      inputCNAPath = inputCNAPath,
      outputFile = outputFile,
      gtfParquetPath = gtfParquetPath,
      driverGenes = driverGenes
    )
  }
}
