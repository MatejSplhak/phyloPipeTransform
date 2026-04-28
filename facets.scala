package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame, Row}
import org.apache.spark.sql.functions._
import java.io.File
import scala.sys.process._

import pipeline.traits.UnifiedTool
import pipeline.config.FacetsPostprocessConfig

object FacetsTool extends UnifiedTool[FacetsPostprocessConfig] {
  
  case class CNVRecord(
    chrom: String,
    sample: String,
    start: Long,
    end: Long,
    major: Int,
    minor: Int,
    total: Int,
    purity: Double
  )

  override def postprocess(spark: SparkSession, config: FacetsPostprocessConfig): Unit = {
    import spark.implicits._

    val vcfPaths = config.inputVcfPaths
    val isMultisample = vcfPaths.size > 1

    println(s"\n=== Facets Postprocessing (${if (isMultisample) "multisample" else "single-sample"}) ===")
    println(s"[INFO] Processing ${vcfPaths.size} VCF file(s)")

    // Validate all files exist
    vcfPaths.foreach { path =>
      val f = new File(path)
      if (!f.exists()) {
        throw new RuntimeException(s"VCF file not found: $path")
      }
    }

    val sampleDFs = vcfPaths.map { vcfPath =>
      val sampleName = deriveSampleName(new File(vcfPath).getName)
      println(s"[INFO] Processing: $vcfPath => sample=$sampleName")
      parseSingleVcf(spark, vcfPath, sampleName)
    }

    val cnaDataFrame = sampleDFs.reduce(_ union _)
      .orderBy($"chrom", $"start", $"sample")

    // Write to exact output file path
    val outputFile = new File(config.outputFilePath)
    val parentDir = outputFile.getParentFile
    if (parentDir != null && !parentDir.exists()) {
      parentDir.mkdirs()
    }

    val tempDir = config.outputFilePath + "_TEMP"

    cnaDataFrame.coalesce(1)
      .write
      .mode("overwrite")
      .option("header", "true")
      .option("delimiter", "\t")
      .csv(tempDir)

    cleanupSparkOutput(tempDir, config.outputFilePath)
    
    println(s"Facets CNA data saved to: ${config.outputFilePath}")
  }

  /**
   * Parse a single FACETS VCF into a DataFrame of CNVRecords.
   * Extracts TCN_EM, LCN_EM, CF_EM from the INFO field.
   */
  private def parseSingleVcf(spark: SparkSession, vcfPath: String, sampleName: String): DataFrame = {
    import spark.implicits._

    val rawLines = spark.read.textFile(vcfPath)
    
    val filteredLines = rawLines.filter(line => !line.startsWith("##"))
    
    val cleanedLines = filteredLines.map(line => 
      if (line.startsWith("#CHROM")) line.substring(1) else line
    )

    val vcfDf = spark.read
      .option("header", "true")
      .option("delimiter", "\t")
      .csv(cleanedLines)

    val processedDf = vcfDf.select(
      col("CHROM").as("chrom"),
      col("POS").cast("long").as("start"),
      regexp_extract(col("INFO"), "END=([0-9]+)", 1).cast("long").as("end"),
      regexp_extract(col("INFO"), "TCN_EM=([0-9.]+)", 1).cast("double").as("total_raw"),
      regexp_extract(col("INFO"), "LCN_EM=([0-9.]+)", 1).cast("double").as("minor_raw"),
      regexp_extract(col("INFO"), "CF_EM=([0-9.]+)", 1).cast("double").as("purity")
    )

    processedDf.map { row =>
      val total = Option(row.get(3)).map(_.toString.toDouble.toInt).getOrElse(2)
      val minor = Option(row.get(4)).map(_.toString.toDouble.toInt).getOrElse(0)
      val major = total - minor
      
      val chromRaw = row.getAs[String]("chrom")
      val chromNormalized = if (chromRaw.startsWith("chr")) chromRaw else s"chr$chromRaw"
      
      CNVRecord(
        chrom = chromNormalized,
        sample = sampleName,
        start = row.getAs[Long]("start"),
        end = row.getAs[Long]("end"),
        major = major,
        minor = minor,
        total = total,
        purity = row.getAs[Double]("purity")
      )
    }.as[CNVRecord].toDF()
  }

  /**
   * Derive sample name from VCF filename.
   * Strips everything from the first '.' onward.
   * e.g. "CRUK0001_SU_T1-R1.facets.vcf" => "CRUK0001_SU_T1-R1"
   */
  private def deriveSampleName(filename: String): String = {
    val dotIdx = filename.indexOf('.')
    if (dotIdx > 0) filename.substring(0, dotIdx) else filename
  }

  override def main(args: Array[String]): Unit = {
    
    val task = args(0)
    val taskArgs = args.drop(1)
    
    val spark = SparkSession.builder()
      .appName(s"Facets-$task")
      .master("local[*]")
      .getOrCreate()
    
    val config = buildConfig(taskArgs)
    spark.sparkContext.setLogLevel("WARN")
    
    try {
      task match {
      case "preprocess" => preprocess(spark, config)
      case "process" => process(spark, config)
      case "postprocess" => postprocess(spark, config)
      case _ => println("Unknown task")
      }
    } catch {
      case e: Exception =>
        System.err.println(s"Facets Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def cleanupSparkOutput(sparkOutputFolder: String, finalOutputFilePath: String): Unit = {
    val sparkDir = new File(sparkOutputFolder)
    val partFileOption = sparkDir.listFiles().find(_.getName.startsWith("part-"))
    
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
  
  private def buildConfig(args: Array[String]): FacetsPostprocessConfig = {
    val argMap = parseArgs(args)
    
    if (!argMap.contains("input-vcfs") || !argMap.contains("output")) {
      System.err.println("Usage: postprocess --input-vcfs <vcf1,vcf2,...> --output <outputFilePath>")
      sys.exit(1)
    }

    val vcfPaths = argMap("input-vcfs").split(",").map(_.trim).toSeq
    
    FacetsPostprocessConfig(
      inputVcfPaths = vcfPaths,
      outputFilePath = argMap("output")
    )
  }
  
  private def parseArgs(args: Array[String]): Map[String, String] = {
    val map = scala.collection.mutable.Map[String, String]()
    var i = 0
    while (i < args.length) {
      if (args(i).startsWith("--") && i + 1 < args.length) {
        map(args(i).stripPrefix("--")) = args(i + 1)
        i += 2
      } else {
        i += 1
      }
    }
    map.toMap
  }

}
