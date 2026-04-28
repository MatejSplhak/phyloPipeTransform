package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame, Row}
import org.apache.spark.sql.functions._
import java.io.File
import scala.sys.process._

import pipeline.traits.UnifiedTool
import pipeline.config.{
  HatchetConfig,
  HatchetPreprocessConfig,
  HatchetPostprocessConfig
}

object HatchetTool extends UnifiedTool[HatchetConfig] {

  case class CloneInfo(
      cloneName: String,
      major: Int,
      minor: Int,
      cellularPrevalence: Double
  )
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

  override def preprocess(spark: SparkSession, config: HatchetConfig): Unit =
    config match {
      case c: HatchetPreprocessConfig =>
        println(s"\n=== Starting HATCHet Preprocessing ===")

        val (minCov, maxCov) = getCoverageThresholds(c.isWGS)
        val configContent = buildConfig(c, minCov, maxCov)
        val finalPath = writeConfig(c, configContent)

        println(s"=== HATCHet Preprocessing Complete ===")
        println(s"Config File: $finalPath")
        println(s"Sequence Mode: ${if (c.isWGS) "WGS" else "WES"}")
        println(s"Processes: ${c.processes}")

      case _ =>
        throw new IllegalArgumentException(
          "preprocess requires HatchetPreprocessConfig"
        )
    }

  override def postprocess(spark: SparkSession, config: HatchetConfig): Unit =
    config match {
      case c: HatchetPostprocessConfig =>
        import spark.implicits._

        val isMultisample = c.inputPaths.size > 1

        println(
          s"\n=== HATCHet Postprocessing (${if (isMultisample) "multisample"
            else "single-sample"}) ==="
        )

        // Validate all input files exist
        c.inputPaths.foreach { path =>
          val f = new File(path)
          if (!f.exists()) {
            throw new RuntimeException(s"HATCHet results file not found: $path")
          }
        }

        // Process each input file, extract dominant clones, union results
        val sampleDFs = c.inputPaths.map { inputPath =>
          println(s"[INFO] Processing: $inputPath")
          parseSingleHatchetResult(spark, inputPath)
        }

        val cnaDataFrame = sampleDFs
          .reduce(_ union _)
          .orderBy($"chrom", $"start", $"sample")

        println(s"\n[INFO] Total CNA records: ${cnaDataFrame.count()}")
        cnaDataFrame.show(20, truncate = false)

        // Write to exact output file path
        val outputFile = new File(c.outputFilePath)
        val parentDir = outputFile.getParentFile
        if (parentDir != null && !parentDir.exists()) {
          parentDir.mkdirs()
        }

        val tempDir = c.outputFilePath + "_TEMP"

        cnaDataFrame
          .coalesce(1)
          .write
          .mode("overwrite")
          .option("header", "true")
          .option("delimiter", "\t")
          .csv(tempDir)

        cleanupSparkOutput(tempDir, c.outputFilePath)

        println(s"HATCHet CNA data saved to: ${c.outputFilePath}")

      case _ =>
        throw new IllegalArgumentException(
          "postprocess requires HatchetPostprocessConfig"
        )
    }

  /** Parse a single HATCHet best.bbc.ucn result file and extract dominant
    * clones.
    */
  private def parseSingleHatchetResult(
      spark: SparkSession,
      inputPath: String
  ): DataFrame = {
    import spark.implicits._

    val hatchetDF = spark.read
      .option("header", "true")
      .option("delimiter", "\t")
      .csv(inputPath)

    val renamedDf = hatchetDF.select(hatchetDF.columns.map {
      case "#CHR" => col("#CHR").as("chrom")
      case other  => col(other).as(other.toLowerCase)
    }: _*)

    val numClones = renamedDf.columns.count(_.startsWith("cn_clone"))

    extractDominantClones(spark, renamedDf, numClones)
  }

  override def main(args: Array[String]): Unit = {

    val task = args(0)
    val taskArgs = args.drop(1)

    val spark = SparkSession
      .builder()
      .appName(s"HATCHet-$task")
      .master("local[*]")
      .getOrCreate()

    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "-t" | "preprocess" => runPreprocess(spark, taskArgs)
        case "postprocess"       => runPostprocess(spark, taskArgs)
        case _                   =>
          System.err.println(s"Unknown task: $task")
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"HATCHet Error: ${e.getMessage}")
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

  private def getCoverageThresholds(wgs: Boolean): (Int, Int) = {
    if (wgs) (8, 300) else (20, 1000)
  }

  private def buildConfig(
      config: HatchetPreprocessConfig,
      minC: Int,
      maxC: Int
  ): String = {
    val file = new File(config.outputDir)
    val parentDir = Option(file.getParent).getOrElse(".")
    
    s"""
[run]
normal = ${config.normalBam}
bams = ${config.tumorBams}
reference = ${config.reference}
samples = ${config.sampleName}
chromosomes = 
output = $parentDir
# Execution Runtime (All steps True by default)
genotype_snps = True
count_alleles = True
count_reads = True
combine_counts = True
cluster_bins = True
plot_bins = True
compute_cn = True
plot_cn = True
verbose = True
solver = highs
processes = ${config.processes}
[download_panel]
ref_panel = 1000GP_Phase3
refpaneldir = ${config.refPanel}
[genotype_snps]
reference_version = hg38
chr_notation = True
mincov = $minC
maxcov = $maxC
snps = ${config.snps}
[combine_counts]
msr = 5000
mtr = 5000
[cluster_bins]
diploidbaf = 0.08
minK = 2
maxK = 30
[plot_bins]
sizethreshold = 0.01
figsize = "6,3"
[compute_cn]
clones = 2,4
seeds = 400
minprop = 0.03
diploidcmax = 6
tetraploidcmax = 12
ghostprop = 0.35
limitinc = 0.6
""".trim
  }

  private def writeConfig(
      config: HatchetPreprocessConfig,
      content: String
  ): String = {
    val file = new File(config.outputDir)
    val parent = file.getParentFile
    if (parent != null && !parent.exists()) parent.mkdirs()
    val pw = new java.io.PrintWriter(file)
    try {
      pw.write(content)
    } finally {
      pw.close()
    }
    file.getAbsolutePath
  }

  private def extractDominantClones(
      spark: SparkSession,
      renamedDf: DataFrame,
      numClones: Int
  ): DataFrame = {
    import spark.implicits._

    renamedDf
      .map { row =>
        val chrom = row.getAs[String]("chrom")
        val start = row.getAs[String]("start").toLong
        val end = row.getAs[String]("end").toLong
        val sample = row.getAs[String]("sample")
        val uNormal = row.getAs[String]("u_normal").toDouble
        val tumorPurity = 1.0 - uNormal

        val cnNormal = row.getAs[String]("cn_normal").split("\\|")
        val majNormal = cnNormal(0).toInt
        val minNormal = cnNormal(1).toInt

        val clones = scala.collection.mutable.ArrayBuffer[CloneInfo]()

        for (i <- 1 to numClones) {
          val cnVal = row.getAs[String](s"cn_clone$i")
          val uVal = row.getAs[String](s"u_clone$i")
          if (cnVal != null && uVal != null) {
            val parts = cnVal.split("\\|")
            clones += CloneInfo(
              s"clone$i",
              parts(0).toInt,
              parts(1).toInt,
              uVal.toDouble
            )
          }
        }

        val maxCPClone = clones.maxBy(_.cellularPrevalence)
        CNVRecord(
          chrom,
          sample,
          start,
          end,
          maxCPClone.major,
          maxCPClone.minor,
          maxCPClone.major + maxCPClone.minor,
          tumorPurity
        )
      }
      .as[CNVRecord]
      .orderBy($"chrom", $"start")
      .toDF()
  }

  private def runPreprocess(spark: SparkSession, args: Array[String]): Unit = {
    if (args.length < 8) {
      System.err.println(
        "Preprocessing requires: normalBam tumorBams reference outputDir refPanel isWGS sampleNames snps [processes]"
      )
      sys.exit(1)
    }

    val config = HatchetPreprocessConfig(
      normalBam = args(0),
      tumorBams = args(1),
      reference = args(2),
      outputDir = args(3),
      refPanel = args(4),
      isWGS = args(5).toBoolean,
      sampleName = args(6),
      snps = args(7),
      processes = if (args.length > 8) args(8).toInt else 4
    )

    preprocess(spark, config)
  }

  private def runPostprocess(spark: SparkSession, args: Array[String]): Unit = {
    val argMap = parseArgs(args)

    if (!argMap.contains("input-paths") || !argMap.contains("output")) {
      System.err.println(
        "Postprocessing requires: --input-paths <file1,file2,...> --output <outputFilePath>"
      )
      sys.exit(1)
    }

    val inputPaths = argMap("input-paths").split(",").map(_.trim).toSeq

    val config = HatchetPostprocessConfig(
      inputPaths = inputPaths,
      outputFilePath = argMap("output")
    )

    postprocess(spark, config)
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
