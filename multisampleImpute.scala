package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame}
import org.apache.spark.sql.functions._
import java.io.{File, FileInputStream, FileOutputStream, BufferedReader, InputStreamReader, BufferedWriter, OutputStreamWriter}
import java.util.zip.{GZIPInputStream, GZIPOutputStream}
import scala.io.Source
import scala.sys.process._
import scala.collection.mutable

import pipeline.traits.UnifiedTool
import pipeline.config.MultiSampleImputeConfig

object MultiSampleImputeTool extends UnifiedTool[MultiSampleImputeConfig] {

  case class SampleFile(
      patientID: String,
      sampleID: String,
      filePath: String,
      isBloodSample: Boolean
  )

  override def preprocess(
      spark: SparkSession,
      config: MultiSampleImputeConfig
  ): Unit = {
    println("[INFO] No preprocess defined. Skipping preprocess.")
  }

  override def process(
      spark: SparkSession,
      config: MultiSampleImputeConfig
  ): Unit = {
    println("\n=== Preparing MultiSample Impute Input ===")
    println(s"VCF inputs: ${config.vcfInputs}")
    println(s"BAM inputs: ${config.bamInputs}")

    if (config.bamInputs.isEmpty) {
      throw new RuntimeException(s"BAM file string empty")
    }
    if (config.vcfInputs.isEmpty) {
      throw new RuntimeException(s"VCF file string empty")
    }
    if (
      config.bamInputs.split(",").length != config.vcfInputs.split(",").length
    ) {
      throw new RuntimeException(
        s"BAM has ${config.bamInputs.split(",").length} files but VCF has ${config.vcfInputs.split(",").length} files"
      )
    }

    executeImputationScript(config, config.vcfInputs, config.bamInputs)
  }
  override def postprocess(
      spark: SparkSession,
      config: MultiSampleImputeConfig
  ): Unit = {
    println("\n=== Starting Postprocess: Mapping Genotypes ===")
    
    // 1. Parse Input VCFs sequentially into an Array of Maps
    val vcfFiles = config.vcfInputs.split(",")
    val genotypeMaps = vcfFiles.map { vcfFile =>
      val map = scala.collection.mutable.Map[String, String]()
      val inStream = if (vcfFile.endsWith(".gz")) {
        new java.util.zip.GZIPInputStream(new java.io.FileInputStream(vcfFile))
      } else {
        new java.io.FileInputStream(vcfFile)
      }
      val reader = new java.io.BufferedReader(new java.io.InputStreamReader(inStream))
      
      var sampleName = ""
      var line = reader.readLine()
      while (line != null) {
        if (line.startsWith("#CHROM")) {
          val fields = line.split("\t")
          if (fields.length > 9) {
            sampleName = fields(9)
          }
        } else if (!line.startsWith("#")) {
          // Data line
          val fields = line.split("\t")
          if (fields.length > 9) {
            val chrom = fields(0).replace("chr", "") // normalize just in case
            val pos = fields(1)
            val ref = fields(3)
            val alt = fields(4)
            val formatStr = fields(8)
            val sampleData = fields(9)
            
            val formatParts = formatStr.split(":")
            val sampleParts = sampleData.split(":")
            val gtIndex = formatParts.indexOf("GT")
            
            if (gtIndex >= 0 && sampleParts.length > gtIndex) {
              val gt = sampleParts(gtIndex)
              val key = s"${chrom}_${pos}_${ref}_${alt}"
              map(key) = gt
            }
          }
        }
        line = reader.readLine()
      }
      reader.close()
      println(s"Loaded ${map.size} genotypes for sample: $sampleName from $vcfFile")
      map
    }

    // 2. Rewrite the Output VCF
    val outputFile = config.outputDir
    val tempFileUncompressed = outputFile + ".tmp.vcf"
    println(s"Mapping genotypes in merged VCF: $outputFile to temporary file: $tempFileUncompressed")
    
    val outInStream = if (outputFile.endsWith(".gz")) {
      new java.util.zip.GZIPInputStream(new java.io.FileInputStream(outputFile))
    } else {
      new java.io.FileInputStream(outputFile)
    }
    val outReader = new java.io.BufferedReader(new java.io.InputStreamReader(outInStream))
    
    val outWriter = new java.io.BufferedWriter(new java.io.FileWriter(tempFileUncompressed))

    var mergedSamples = Array[String]()

    var outLine = outReader.readLine()
    while (outLine != null) {
      if (outLine.startsWith("#CHROM")) {
        val fields = outLine.split("\t")
        if (fields.length > 9) {
          mergedSamples = fields.drop(9)
        }
        outWriter.write(outLine)
        outWriter.newLine()
      } else if (outLine.startsWith("#")) {
        outWriter.write(outLine)
        outWriter.newLine()
      } else {
        // Data line
        val fields = outLine.split("\t").toBuffer
        if (fields.length > 9) {
          val chrom = fields(0).replace("chr", "")
          val pos = fields(1)
          val ref = fields(3)
          val alt = fields(4)
          val formatStr = fields(8)
          
          val formatParts = formatStr.split(":")
          val gtIndex = formatParts.indexOf("GT")
          
          var shouldWrite = true
          if (gtIndex >= 0) {
            val key = s"${chrom}_${pos}_${ref}_${alt}"
            
            // Check if variant exists in ANY consensus VCF
            var foundInAnyConsensus = false
            for (i <- mergedSamples.indices) {
              if (i < genotypeMaps.length && genotypeMaps(i).contains(key)) {
                foundInAnyConsensus = true
              }
            }
            
            if (!foundInAnyConsensus) {
              shouldWrite = false
            } else {
              // Loop over samples in the merged VCF
              for (i <- mergedSamples.indices) {
                if (i < genotypeMaps.length) {
                  val sampleIndex = 9 + i
                  val sampleData = fields(sampleIndex)
                  
                  val consensusGt = if (genotypeMaps(i).contains(key)) {
                    genotypeMaps(i)(key)
                  } else {
                    "0/0" // Force 0/0 for samples lacking this variant
                  }
                  
                  val sampleParts = sampleData.split(":").toBuffer
                  if (sampleParts.length > gtIndex) {
                    sampleParts(gtIndex) = consensusGt
                    fields(sampleIndex) = sampleParts.mkString(":")
                  } else if (sampleParts.isEmpty || sampleData == ".") {
                    // Reconstruct sufficient parts if missing
                    val newParts = Array.fill(formatParts.length)(".")
                    newParts(gtIndex) = consensusGt
                    fields(sampleIndex) = newParts.mkString(":")
                  }
                }
              }
            }
          }
          
          if (shouldWrite) {
            // Write the modified line
            outWriter.write(fields.mkString("\t"))
            outWriter.newLine()
          }
        }
      }
      outLine = outReader.readLine()
    }
    
    outReader.close()
    outWriter.close()

    // 3. Replace Original with Temp and Re-index
    import scala.sys.process._
    val origFile = new java.io.File(outputFile)
    origFile.delete()
    
    if (outputFile.endsWith(".gz")) {
      println(s"Compressing with bgzip...")
      Seq("bgzip", "-f", tempFileUncompressed).!
      val compressedTemp = tempFileUncompressed + ".gz"
      new java.io.File(compressedTemp).renameTo(origFile)
      println(s"Re-indexing $outputFile with tabix...")
      val exitCode = Seq("tabix", "-p", "vcf", outputFile).!
      if (exitCode != 0) {
        println(s"[WARNING] tabix failed with exit code $exitCode")
      }
    } else {
      new java.io.File(tempFileUncompressed).renameTo(origFile)
    }
    
    println(s"Genotype mapping completed and replaced original $outputFile")
    println("=== Postprocess Complete ===")
  }

  override def main(args: Array[String]): Unit = {
    val task = args(0)
    val config = buildConfig(args.drop(1))

    val spark = SparkSession
      .builder()
      .appName(s"MultiSampleImpute-$task")
      .master("local[*]")
      .getOrCreate()

    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "preprocess" => preprocess(spark, config)
        case "process"    =>
          println("[PROCESS] Executing imputation pipeline")
          process(spark, config)
        case "postprocess" => postprocess(spark, config)
        case _             =>
          System.err.println(s"Unknown task: $task")
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"MultiSampleImpute Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def executeImputationScript(
      config: MultiSampleImputeConfig,
      vcfs: String,
      bams: String
  ): Unit = {
    val outputFile = s"${config.outputDir}"

    println(s"  BAM files: $bams")
    println(s"  VCF files: $vcfs")
    println(s"  Output: $outputFile")

    // Build the command
    val cmd = Seq(
      "bash",
      config.scriptPath,
      "-r",
      config.referenceGenome,
      "-b",
      bams,
      "-v",
      vcfs,
      "-o",
      outputFile
    )

    println(s"  Executing: ${cmd.mkString(" ")}")

    // Execute the script
    val exitCode = cmd.!

    if (exitCode != 0) {
      throw new RuntimeException(
        s"Script execution failed with exit code $exitCode"
      )
    }

    println(s"Completed successfully")
  }

  private def buildConfig(args: Array[String]): MultiSampleImputeConfig = {
    if (args.length < 5) {
      System.err.println(
        "Usage: <vcfInputs> <bamInputs> <referenceGenome> <outputDir> [scriptPath]"
      )
      sys.exit(1)
    }

    val vcfInputs = args(0)
    val bamInputs = args(1)
    val referenceGenome = args(2)
    val outputDir = args(3)
    val scriptPath =
      if (args.length > 4) args(4) else "./force_quantify_and_merge.sh"

    MultiSampleImputeConfig(
      vcfInputs = vcfInputs,
      bamInputs = bamInputs,
      referenceGenome = referenceGenome,
      outputDir = outputDir,
      scriptPath = scriptPath
    )
  }

}
