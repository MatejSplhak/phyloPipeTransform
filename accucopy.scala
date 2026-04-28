package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame, Row}
import org.apache.spark.sql.functions._
import java.io.File
import scala.sys.process._
import scala.util.{Try, Success, Failure}

import pipeline.traits.UnifiedTool
import pipeline.config.AccucopyPostprocessConfig

object AccucopyTool extends UnifiedTool[AccucopyPostprocessConfig] {
  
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
 
  override def postprocess(spark: SparkSession, config: AccucopyPostprocessConfig): Unit = {
    import spark.implicits._
    
    println("\n=== Processing Accucopy Data ===")
    val purityValue = extractPurityFromInfer(spark, config.inferInputPath)
    
    // --- Step 2: Parse CNV File ---
    val cnvLines = spark.read.textFile(config.cnvInputPath)
      .filter(line => !line.trim.startsWith("#") && line.trim.nonEmpty)
    val rawCnvDf = spark.read
      .option("header", "true")
      .option("delimiter", "\t") 
      .csv(cnvLines)
    
    // --- Step 3: Transform to CNVRecord ---
    val finalDs = transformToCNVRecord(spark, rawCnvDf, purityValue, config.sampleName)
    
    val tempDir = s"${config.outputDir}/accucopy_temp_output"
    val finalPath = s"${config.outputDir}/accucopy_cna.tsv"
    
    finalDs.toDF().coalesce(1)
      .write
      .mode("overwrite")
      .option("header", "true")
      .option("delimiter", "\t")
      .csv(tempDir)
    
    cleanupSparkOutput(tempDir, finalPath)
    
    println("\n=== Accucopy Processing Complete ===")
  }

  override def main(args: Array[String]): Unit = {

    val task = args(0)
    val taskArgs = args.drop(1)
    val config = buildConfig(taskArgs)
    
    val spark = SparkSession.builder()
      .appName(s"Accucopy-$task")
      .getOrCreate()
    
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
        System.err.println(s"Accucopy Error: ${e.getMessage}")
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
        if (moveCommand.! != 0) System.err.println(s"ERROR: mv failed")
        Seq("rm", "-rf", sparkOutputFolder).!
        println(s"Success: $finalOutputFilePath")
      case None =>
        System.err.println(s"ERROR: No part file found in $sparkOutputFolder")
    }
  }
  
  private def extractPurityFromInfer(spark: SparkSession, inferInputPath: String): Double = {
    try {
      val inferLines = spark.read.textFile(inferInputPath)
        .filter(line => !line.trim.startsWith("#") && line.trim.nonEmpty)
      val inferDf = spark.read
        .option("header", "true")
        .option("delimiter", "\t") 
        .csv(inferLines)
      
      inferDf.select("purity").first().getString(0).toDouble
    } catch {
      case _: Exception => 1.0
    }
  }
  
  private def parseDoubleSafe(s: String): Double = {
    Try(s.toDouble).getOrElse(0.0)
  }
  
  private def transformToCNVRecord(
    spark: SparkSession,
    rawCnvDf: DataFrame,
    purityValue: Double,
    sampleName: String
  ): org.apache.spark.sql.Dataset[CNVRecord] = {
    import spark.implicits._

    rawCnvDf.map { row =>
      val rawChrom = row.getAs[String]("chr")
      val chrom = if (rawChrom.startsWith("chr")) rawChrom else s"chr$rawChrom"

      val start = parseDoubleSafe(row.getAs[String]("start")).toLong
      val end = parseDoubleSafe(row.getAs[String]("end")).toLong

      val cpStr = row.getAs[String]("cp")
      val totalDouble = parseDoubleSafe(cpStr)
      val total = math.round(totalDouble).toInt

      val majStr = row.getAs[String]("major_allele_cp")

      val (major, minor) = if (majStr == "NA" || majStr == null) {
        (total, 0)
      } else {
        val majVal = math.round(parseDoubleSafe(majStr)).toInt
        val minVal = total - majVal
        (majVal, minVal)
      }

      val finalMinor = if (minor < 0) 0 else minor
      val finalMajor = if (minor < 0) total else major

      CNVRecord(
        chrom = chrom,
        sample = sampleName,
        start = start,
        end = end,
        major = finalMajor,
        minor = finalMinor,
        total = total,
        purity = purityValue
      )
    }
  }
  
  
  private def buildConfig(args: Array[String]): AccucopyPostprocessConfig = {
    if (args.length < 3) {
        System.err.println("Postprocessing requires: cnvInputPath inferInputPath outputDir [sampleName] [gtfParquetPath] [driverGenesFile]")
        sys.exit(1)
      }
    AccucopyPostprocessConfig(
      cnvInputPath = args(0),
      inferInputPath = args(1),
      outputDir = args(2),
      sampleName = if (args.length > 3) args(3) else "ACCUCOPY_SAMPLE",
      gtfParquetPath = "",
      driverGenes = Seq()
    )
  }
}
