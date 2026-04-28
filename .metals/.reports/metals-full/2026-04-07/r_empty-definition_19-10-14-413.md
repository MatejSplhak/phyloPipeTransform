error id: file:///C:/Users/splhak/Desktop/phyloPipeTransform/conipher.scala:pipeline/config/ConipherConfig#clusterFile.
file:///C:/Users/splhak/Desktop/phyloPipeTransform/conipher.scala
empty definition using pc, found symbol in pc: pipeline/config/ConipherConfig#clusterFile.
empty definition using semanticdb
empty definition using fallback
non-local guesses:
	 -org/apache/spark/sql/functions/config/clusterFile.
	 -org/apache/spark/sql/functions/config/clusterFile#
	 -org/apache/spark/sql/functions/config/clusterFile().
	 -spark/implicits/config/clusterFile.
	 -spark/implicits/config/clusterFile#
	 -spark/implicits/config/clusterFile().
	 -config/clusterFile.
	 -config/clusterFile#
	 -config/clusterFile().
	 -scala/Predef.config.clusterFile.
	 -scala/Predef.config.clusterFile#
	 -scala/Predef.config.clusterFile().
offset: 1016
uri: file:///C:/Users/splhak/Desktop/phyloPipeTransform/conipher.scala
text:
```scala
package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame}
import org.apache.spark.sql.functions._
import java.io.File

import pipeline.traits.UnifiedTool
import pipeline.config.ConipherConfig

object ConipherTool extends UnifiedTool[ConipherConfig] {

  override def preprocess(
      spark: SparkSession,
      config: ConipherConfig
  ): Unit = {
    import spark.implicits._

    println("\n=== CONIPHER Preprocessing ===")
    println(
      s"[INFO] Cluster File (PyClone-VI postprocess): ${config.clusterFile}"
    )
    println(s"[INFO] VCF File (imputed multisample):        ${config.vcfFile}")
    println(s"[INFO] Case ID:                               ${config.caseId}")
    println(
      s"[INFO] Output:                                ${config.outputDir}"
    )

    // --- 1. Read PyClone-VI postprocess output ---
    val clusterFile = new File(config.clusterFile)
    if (!clusterFile.exists()) {
      throw new RuntimeException(
        s"Cluster file not found: ${config.clust@@erFile}"
      )
    }

    val clusterDF = spark.read
      .option("header", "true")
      .option("delimiter", "\t")
      .option("inferSchema", "true")
      .csv(clusterFile.getAbsolutePath)

    println(s"[INFO] Cluster file rows: ${clusterDF.count()}")
    println(s"[INFO] Cluster file columns: ${clusterDF.columns.mkString(", ")}")

    // Extract chr and pos from mutation_id (format: "chr11_18137295")
    val clusterWithPos = clusterDF
      .withColumn(
        "_chr_raw",
        regexp_extract($"mutation_id", """^(chr?\w+)_(\d+)$""", 1)
      )
      .withColumn(
        "_pos_raw",
        regexp_extract($"mutation_id", """^(chr?\w+)_(\d+)$""", 2).cast("long")
      )

    // --- 2. Parse multisample VCF for REF/ALT alleles ---
    val vcfFile = new File(config.vcfFile)
    if (!vcfFile.exists()) {
      throw new RuntimeException(s"VCF file not found: ${config.vcfFile}")
    }

    println(s"[INFO] Parsing VCF for REF/ALT: ${vcfFile.getAbsolutePath}")

    val vcfLines = spark.sparkContext.textFile(vcfFile.getAbsolutePath)

    val refAltRows = vcfLines
      .filter(line => !line.startsWith("#") && line.trim.nonEmpty)
      .map { line =>
        val fields = line.split("\t")
        val chrom = fields(0)
        val pos = fields(1).toLong
        val ref = fields(3)
        val alt = fields(4)
        // Build lookup key matching the mutation_id format: "chr11_18137295"
        val lookupKey = s"${chrom}_$pos"
        (lookupKey, chrom, pos, ref, alt)
      }

    val refAltDF = spark
      .createDataFrame(refAltRows)
      .toDF("_vcf_key", "vcf_chr", "vcf_pos", "ref_allele", "alt_allele")
      .dropDuplicates("_vcf_key")

    println(s"[INFO] VCF variants parsed: ${refAltDF.count()}")

    // --- 3. Join cluster data with VCF to get REF/ALT ---
    val withRefAlt = clusterWithPos
      .join(
        refAltDF,
        clusterWithPos("mutation_id") === refAltDF("_vcf_key"),
        "left"
      )
      .drop("_vcf_key")

    println(s"[INFO] After VCF join: ${withRefAlt.count()} rows")
    val result = withRefAlt
      .withColumn("CASE_ID", lit(config.caseId))
      .withColumn("SAMPLE", $"sample_id")
      .withColumn("CHR", $"_chr_raw")
      .withColumn("POS", $"_pos_raw")
      .withColumn("REF", coalesce($"ref_allele", lit(".")))
      .withColumn("ALT", coalesce($"alt_allele", lit(".")))
      .withColumn("REF_COUNT", $"ref_counts".cast("int"))
      .withColumn("VAR_COUNT", $"alt_counts".cast("int"))
      .withColumn("DEPTH", ($"ref_counts" + $"alt_counts").cast("int"))
      .withColumn("CLUSTER", $"cluster_id".cast("int"))
      .withColumn("COPY_NUMBER_A", $"major_cn".cast("int"))
      .withColumn("COPY_NUMBER_B", $"minor_cn".cast("int"))
      .withColumn("ACF", $"purity".cast("double"))
      .withColumn("PLOIDY", lit(2))
      .withColumn("CCF_OBS", $"cp".cast("double"))
      .withColumn("CCF_PHYLO", $"cp".cast("double"))
      .withColumn(
        "_total_cn",
        ($"COPY_NUMBER_A" + $"COPY_NUMBER_B").cast("double")
      )
      .withColumn(
        "_vaf",
        when(
          $"DEPTH" > 0,
          $"VAR_COUNT".cast("double") / $"DEPTH".cast("double")
        )
          .otherwise(0.0)
      )
      .withColumn(
        "MUT_COPY",
        when(
          $"ACF" > 0 && $"CCF_OBS" > 0,
          round(
            $"_vaf" * ($"ACF" * $"_total_cn" + lit(2.0) * (lit(
              1.0
            ) - $"ACF")) / ($"ACF" * $"CCF_OBS")
          )
        ).otherwise(0)
      )
      .select(
        $"CASE_ID",
        $"SAMPLE",
        $"CHR",
        $"POS",
        $"REF",
        $"ALT",
        $"REF_COUNT",
        $"VAR_COUNT",
        $"DEPTH",
        $"CLUSTER",
        $"CCF_PHYLO",
        $"CCF_OBS",
        $"MUT_COPY",
        $"COPY_NUMBER_A",
        $"COPY_NUMBER_B",
        $"ACF",
        $"PLOIDY"
      )
      .orderBy("CLUSTER", "CHR", "POS", "SAMPLE")

    println(s"[INFO] Final CONIPHER input rows: ${result.count()}")

    val outputFile = new File(config.outputDir)
    val parentDir = outputFile.getParentFile
    if (parentDir != null && !parentDir.exists()) {
      parentDir.mkdirs()
    }

    val tempOutputPath = s"${config.outputDir}_TEMP"
    val finalOutputPath = config.outputDir

    result
      .coalesce(1)
      .write
      .mode("overwrite")
      .option("header", "true")
      .option("delimiter", "\t")
      .csv(tempOutputPath)

    val tempDir = new File(tempOutputPath)
    val partFile = Option(tempDir.listFiles())
      .getOrElse(Array.empty[File])
      .find(_.getName.startsWith("part-"))
    partFile match {
      case Some(pf) =>
        java.nio.file.Files.move(
          pf.toPath,
          java.nio.file.Paths.get(finalOutputPath),
          java.nio.file.StandardCopyOption.REPLACE_EXISTING
        )
        deleteDirectory(tempDir)
        println(s"[INFO] CONIPHER input TSV written to: $finalOutputPath")
      case None =>
        throw new RuntimeException(
          s"Failed to find part file in Spark output: $tempOutputPath"
        )
    }

    println("=== CONIPHER Preprocessing Complete ===")
  }

  private def deleteDirectory(dir: File): Unit = {
    if (dir.isDirectory) {
      val files = dir.listFiles()
      if (files != null) files.foreach(deleteDirectory)
    }
    dir.delete()
  }

  override def main(args: Array[String]): Unit = {
    if (args.isEmpty) {
      System.err.println("Usage: <task> [options]")
      System.err.println("Tasks: preprocess")
      System.exit(1)
    }

    val task = args(0)
    val taskArgs = args.drop(1)

    val spark = SparkSession
      .builder()
      .appName(s"Conipher-$task")
      .master("local[*]")
      .getOrCreate()

    val config = buildConfig(taskArgs)
    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "preprocess" => preprocess(spark, config)
        case _            =>
          System.err.println(
            s"Unknown task: $task. Currently supported: 'preprocess'"
          )
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"CONIPHER Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def buildConfig(args: Array[String]): ConipherConfig = {
    var output: Option[String] = None
    var clusterFile: Option[String] = None
    var vcfFile: Option[String] = None
    var caseId: Option[String] = None

    var i = 0
    while (i < args.length) {
      args(i) match {
        case "--output" =>
          output = Some(args(i + 1))
          i += 2
        case "--cluster-file" =>
          clusterFile = Some(args(i + 1))
          i += 2
        case "--vcf-file" =>
          vcfFile = Some(args(i + 1))
          i += 2
        case "--case-id" =>
          caseId = Some(args(i + 1))
          i += 2
        case arg =>
          System.err.println(s"Unknown argument: $arg")
          i += 1
      }
    }

    val missingArgs = Seq(
      ("--output", output),
      ("--cluster-file", clusterFile),
      ("--vcf-file", vcfFile),
      ("--case-id", caseId)
    ).filter(_._2.isEmpty).map(_._1)

    if (missingArgs.nonEmpty) {
      System.err.println("Usage: preprocess [options]")
      System.err.println("Required options:")
      System.err.println("  --output <path>        Output TSV file path")
      System.err.println(
        "  --cluster-file <path>  PyClone-VI postprocessed TSV"
      )
      System.err.println("  --vcf-file <path>      Imputed multisample VCF")
      System.err.println("  --case-id <string>     Case/patient ID")
      System.err.println(s"\nMissing: ${missingArgs.mkString(", ")}")
      sys.exit(1)
    }

    ConipherConfig(
      outputDir = output.get,
      clusterFile = clusterFile.get,
      vcfFile = vcfFile.get,
      caseId = caseId.get
    )
  }
}

```


#### Short summary: 

empty definition using pc, found symbol in pc: pipeline/config/ConipherConfig#clusterFile.