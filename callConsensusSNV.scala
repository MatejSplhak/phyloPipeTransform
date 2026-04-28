package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame, Row}
import org.apache.spark.sql.functions._
import org.apache.spark.sql.types._
import java.io.File
import scala.sys.process._
import scala.util.matching.Regex

import pipeline.traits.UnifiedTool
import pipeline.config.{ConsensusConfig}

object SNVConsensusTool extends UnifiedTool[ConsensusConfig] {

  case class SNVVariant(
      chrom: String,
      pos: Long,
      ref: String,
      alt: String,
      variantKey: String
  )

  case class ConsensusVariant(
      chrom: String,
      pos: Long,
      ref: String,
      alt: String,
      callers: Seq[String],
      callerCount: Int,
      totalVotes: Double,
      passedThreshold: Boolean,
      consensusInfo: String,
      consensusFormat: String,
      consensusTumor: String,
      consensusNormal: String
  )

  case class DiscoveredVCF(
      filePath: String,
      callerName: String,
      patientId: String,
      sampleId: String
  )

  // Universal FORMAT fields that are common across callers
  val UNIVERSAL_FORMAT = "GT:DP:AD:AF"

  override def process(spark: SparkSession, config: ConsensusConfig): Unit = {
    import spark.implicits._

    println(s"\n=== Starting SNV Consensus Calling ===")
    println(s"Input directory: ${config.inputDir}")
    println(s"Mode: ${config.consensusMode}")

    // Discover VCF files from input directory
    val discoveredVCFs = discoverVCFFiles(config)

    if (discoveredVCFs.isEmpty) {
      throw new RuntimeException(
        s"No VCF files found in ${config.inputDir} matching known caller patterns"
      )
    }

    println(s"Found ${discoveredVCFs.size} VCF files:")
    discoveredVCFs.foreach { vcf =>
      val weight = config.getWeight(vcf.callerName)
      println(s"  - ${vcf.callerName}: ${vcf.filePath} (weight: $weight)")
    }

    if (config.consensusMode == "voting") {
      println(s"Minimum votes required: ${config.minVotes}")
      println(s"Caller weights: ${config.callerWeights.mkString(", ")}")
    }

    // Read and parse all VCF files in parallel
    val allVariants = discoveredVCFs.map { vcf =>
      val weight = config.getWeight(vcf.callerName)
      println(
        s"Reading VCF: ${vcf.callerName} from ${vcf.filePath} (weight: $weight)"
      )
      readVCF(spark, vcf.filePath, vcf.callerName, weight, config)
    }

    val combinedVariants = allVariants.reduce(_ union _)

    // Group by variant key and apply consensus logic
    val consensusVariants = if (config.consensusMode == "intersection") {
      applyIntersectionConsensus(
        spark,
        combinedVariants,
        config,
        discoveredVCFs.size
      )
    } else {
      applyVotingConsensus(spark, combinedVariants, config)
    }

    consensusVariants.cache()

    val variantCount = consensusVariants.count()
    println(s"\n=== Consensus Calling Complete ===")
    println(s"Total consensus variants: $variantCount")

    // Create output directory if it doesn't exist
    val outputDir = new File(config.outputDir)
    if (!outputDir.exists()) {
      outputDir.mkdirs()
    }

    val tempPath = config.getActualIntermediatePath
    consensusVariants.write
      .mode("overwrite")
      .parquet(tempPath)

    config.intermediateParquetPath = tempPath
  }

  override def postprocess(
      spark: SparkSession,
      config: ConsensusConfig
  ): Unit = {
    import spark.implicits._

    val consensusDF = spark.read.parquet(config.getActualIntermediatePath)

    val tumorSampleName = config.getTumorSampleName

    val vcfLines = consensusDF
      .orderBy($"chrom", $"pos")
      .filter { row =>
        val tumor = row.getAs[String]("consensusTumor")
        val normal = row.getAs[String]("consensusNormal")

        // Extract GT which is the first field in our UNIVERSAL_FORMAT (GT:DP:AD:AF)
        val tumorGT =
          if (tumor != null && tumor.contains(":")) tumor.split(":")(0)
          else "./."
        val normalGT =
          if (normal != null && normal.contains(":")) normal.split(":")(0)
          else "./."

        // A strict check for diploidy: only allow 0/0, 1/1, 0/1, 1/0 (and phased equivalents)
        val allowedGTs =
          Set("0/0", "1/1", "0/1", "1/0", "0|0", "1|1", "0|1", "1|0", "./.")
        val isDiploid = (gt: String) => allowedGTs.contains(gt)

        isDiploid(tumorGT) && isDiploid(normalGT)
      }
      .map { row =>
        val chrom = row.getAs[String]("chrom")
        val pos = row.getAs[Long]("pos")
        val ref = row.getAs[String]("ref")
        val alt = row.getAs[String]("alt")
        val consensusInfo = row.getAs[String]("consensusInfo")
        val consensusFormat = row.getAs[String]("consensusFormat")
        val consensusTumor = row.getAs[String]("consensusTumor")
        val consensusNormal = row.getAs[String]("consensusNormal")

        // Return VCF line
        s"chr$chrom\t$pos\t.\t$ref\t$alt\t.\tPASS\t$consensusInfo\t$consensusFormat\t$consensusTumor\t$consensusNormal"
      }
      .collect()

    // Write VCF file with proper sample names and dynamic caller headers
    val outputPath = config.getOutputVcfPath

    // Get distinct callers to write to VCF header
    val discoveredCallers = discoverVCFFiles(config)
      .map(_.callerName.toUpperCase)
      .distinct

    writeVCF(outputPath, vcfLines, config, discoveredCallers)

    println(s"=== Postprocessing Complete ===")
    println(s"Unified VCF saved to: $outputPath")

    // Clean up intermediate parquet
    val intermediatePath = config.getActualIntermediatePath
    val intermediateDir = new File(intermediatePath)
    if (intermediateDir.exists()) {
      deleteDirectory(intermediateDir)
      println(s"Deleted intermediate parquet: $intermediatePath")
    }
  }

  private def deleteDirectory(dir: File): Unit = {
    if (dir.isDirectory) {
      dir.listFiles().foreach(deleteDirectory)
    }
    dir.delete()
  }

  private def discoverVCFFiles(
      config: ConsensusConfig
  ): Seq[DiscoveredVCF] = {
    val dir = new File(config.inputDir)
    if (!dir.exists() || !dir.isDirectory) {
      throw new RuntimeException(
        s"Input directory does not exist: ${config.inputDir}"
      )
    }

    dir
      .listFiles()
      .filter(f =>
        f.isFile && (f.getName.endsWith(".vcf.gz") || f.getName
          .endsWith(".vcf"))
      )
      .flatMap { file =>
        val name = file.getName
        val lowerName = name.toLowerCase

        if (
          lowerName.startsWith("norm_") || lowerName.startsWith("annotated_")
        ) {
          None
        } else if (config.callerWeights.nonEmpty) {
          // Find which caller name is in the filename based on config weights
          val matchedCaller = config.callerWeights.keys
            .find(c => lowerName.contains(c.toLowerCase))

          matchedCaller match {
            case Some(callerName) =>
              Some(
                DiscoveredVCF(
                  file.getAbsolutePath,
                  callerName.toLowerCase,
                  config.patientId,
                  config.sampleId
                )
              )
            case None =>
              println(
                s"[WARNING] Skipping file $name as it does not match any caller in config weights"
              )
              None
          }
        } else {
          // If no caller weights are available (e.g. intersection mode), extract without regex
          val baseName = name.replace(".vcf.gz", "").replace(".vcf", "")
          val withoutSuffix = baseName
            .replaceAll("-(passed|filtered|reheadered)$", "")
            .replaceAll("\\.(passed|filtered|reheadered)$", "")
          val callerName = withoutSuffix.split("-").last.toLowerCase

          Some(
            DiscoveredVCF(
              file.getAbsolutePath,
              callerName,
              config.patientId,
              config.sampleId
            )
          )
        }
      }
      .toSeq
  }

  private def extractPatientSampleFromDir(
      inputDir: String
  ): (String, String) = {
    // Extract from directory path: /output/SNVcallingResults/P1/S1/
    val pathPattern: Regex = """.*[/\\](P\d+)[/\\](S\d+)[/\\]?$""".r

    // Check if it matches the standard pattern, otherwise provide safe fallbacks
    inputDir match {
      case pathPattern(patientId, sampleId) => (patientId, sampleId)
      case _                                =>
        println(
          s"Directory $inputDir does not match P1/S1 pattern. Using default test IDs P1/S1."
        )
        ("P1", "S1")
    }
  }

  private def readVCF(
      spark: SparkSession,
      vcfPath: String,
      callerName: String,
      weight: Double,
      config: ConsensusConfig
  ): DataFrame = {
    import spark.implicits._
    val vcfRDD = spark.sparkContext.textFile(vcfPath)

    // Read header to determine sample column order
    val headerLineOpt = vcfRDD.filter(_.startsWith("#CHROM")).take(1).headOption

    var tumorIdx = 9
    var normalIdx = 10

    val expectedNormalName = config.normalSampleName

    if (headerLineOpt.isDefined) {
      val cols = headerLineOpt.get.split("\t")
      if (cols.length > 10) { // Check if there are at least two sample columns
        val s1 = cols(9)
        val s2 = cols(10)

        // Exact case-insensitive match for normal sample name
        if (s1.equalsIgnoreCase(expectedNormalName)) {
          normalIdx = 9
          tumorIdx = 10
        } else if (s2.equalsIgnoreCase(expectedNormalName)) {
          normalIdx = 10
          tumorIdx = 9
        } else {
          println(
            s"[WARNING] Could not find exact normal sample '$expectedNormalName' in VCF header: '$s1', '$s2'. Defaulting to tumor=col9, normal=col10."
          )
        }
      } else if (cols.length == 10) {
        // Only one sample column, assume it's tumor and normal is missing
        normalIdx = -1 // Indicate no normal sample
      }
    }

    val variantsRDD = vcfRDD
      .filter(line => !line.startsWith("#") && line.trim.nonEmpty)
      .map { line =>
        val fields = line.split("\t")
        // VCFs with samples have 10 or 11 columns (FORMAT, TUMOR, and optionally NORMAL)
        if (fields.length < 10) {
          null
        } else {
          val chrom = normalizeChrom(fields(0))
          val pos = fields(1).toLong
          val ref = fields(3).toUpperCase
          val alt = fields(4).toUpperCase.split(",")(0)
          val qual = fields(5)
          val filter = fields(6)
          val info = fields(7)
          val format = fields(8)

          val tumor =
            if (tumorIdx != -1 && fields.length > tumorIdx) fields(tumorIdx)
            else "."
          val normal =
            if (normalIdx != -1 && fields.length > normalIdx) fields(normalIdx)
            else "."

          val variantKey = s"${chrom}_${pos}_${ref}_${alt}"
          (
            variantKey,
            chrom,
            pos,
            ref,
            alt,
            qual,
            filter,
            info,
            format,
            tumor,
            normal,
            callerName,
            weight
          )
        }
      }
      .filter(_ != null)

    spark
      .createDataFrame(variantsRDD)
      .toDF(
        "variantKey",
        "chrom",
        "pos",
        "ref",
        "alt",
        "qual",
        "filter",
        "info",
        "format",
        "tumor",
        "normal",
        "caller",
        "weight"
      )
  }

  private def normalizeChrom(chrom: String): String = {
    chrom.replace("chr", "").replace("Chr", "")
  }

  /** Extracts universal FORMAT fields (GT, DP, AD, AF) from a caller's FORMAT
    * key string and the corresponding sample value string.
    */
  private def extractUniversalSampleValues(
      formatKeys: String,
      sampleValues: String
  ): String = {
    if (
      formatKeys == null || sampleValues == null ||
      formatKeys == "." || sampleValues == "."
    ) {
      return "./.:0:0,0:0.0"
    }

    val keys = formatKeys.split(":")
    val values = sampleValues.split(":")
    val fieldMap: Map[String, String] =
      keys.zip(values).toMap

    val gt = fieldMap.getOrElse("GT", "./.")
    val dp = fieldMap.getOrElse("DP", ".")
    val ad = fieldMap.getOrElse("AD", ".")

    // Compute AF: use caller's AF if available, otherwise derive from AD
    val af = fieldMap.get("AF") match {
      case Some(afVal) if afVal != "." => afVal
      case _                           =>
        // Derive AF from AD (format: ref_count,alt_count)
        if (ad != "." && ad.contains(",")) {
          try {
            val adParts = ad.split(",").map(_.trim.toInt)
            val totalDepth = adParts.sum
            if (totalDepth > 0 && adParts.length > 1) {
              f"${adParts.tail.sum.toDouble / totalDepth}%.4f"
            } else {
              "0.0"
            }
          } catch {
            case _: NumberFormatException => "."
          }
        } else {
          "."
        }
    }

    s"$gt:$dp:$ad:$af"
  }

  /** Extracts the DP (read depth) value from a sample's FORMAT/value pair.
    */
  private def extractDP(formatKeys: String, sampleValues: String): Int = {
    if (formatKeys == null || sampleValues == null) return 0
    val keys = formatKeys.split(":")
    val values = sampleValues.split(":")
    val fieldMap = keys.zip(values).toMap
    fieldMap
      .get("DP")
      .flatMap(v => scala.util.Try(v.toInt).toOption)
      .getOrElse(0)
  }

  /** Merges caller data collected from the groupBy aggregation. Changed to use
    * scala.collection.Seq to match Spark's Row mapping return type
    */
  private def mergeCallerData(
      callers: scala.collection.Seq[String],
      filters: scala.collection.Seq[String],
      formats: scala.collection.Seq[String],
      tumors: scala.collection.Seq[String],
      normals: scala.collection.Seq[String],
      callerCount: Long,
      totalVotes: Double
  ): (String, String, String, String) = {

    // Build per-caller filter annotations for the INFO field
    val perCallerFilters = callers
      .zip(filters)
      .map { case (caller, filter) =>
        s"${caller.toUpperCase}_FILTER=$filter"
      }
      .mkString(";")

    // Consensus INFO: only consensus-level metadata + per-caller filters
    val consensusInfo = Seq(
      s"CALLERS=${callers.mkString(",")}",
      s"CALLER_COUNT=$callerCount",
      f"TOTAL_VOTES=$totalVotes%.1f",
      perCallerFilters
    ).filter(_.nonEmpty).mkString(";")

    // Pick the caller with the highest tumor DP for the "best" sample values
    val tumorDPs = formats.zip(tumors).map { case (fmt, tum) =>
      extractDP(fmt, tum)
    }
    val bestIdx =
      if (tumorDPs.nonEmpty) tumorDPs.zipWithIndex.maxBy(_._1)._2 else 0

    val bestFormat = if (formats.nonEmpty) formats(bestIdx) else "."
    val bestTumor = if (tumors.nonEmpty) tumors(bestIdx) else "."
    val bestNormal = if (normals.nonEmpty) normals(bestIdx) else "."

    // Extract universal fields from the best caller's data
    val consensusTumor = extractUniversalSampleValues(bestFormat, bestTumor)
    val consensusNormal = extractUniversalSampleValues(bestFormat, bestNormal)

    (consensusInfo, UNIVERSAL_FORMAT, consensusTumor, consensusNormal)
  }

  private def applyIntersectionConsensus(
      spark: SparkSession,
      combinedVariants: DataFrame,
      config: ConsensusConfig,
      totalCallers: Int
  ): DataFrame = {
    import spark.implicits._

    val aggregated = combinedVariants
      .groupBy("variantKey", "chrom", "pos", "ref", "alt")
      .agg(
        collect_list("caller").as("callers"),
        count("*").as("callerCount"),
        sum("weight").as("totalVotes"),
        collect_list("filter").as("filters"),
        collect_list("format").as("formats"),
        collect_list("tumor").as("tumors"),
        collect_list("normal").as("normals")
      )
      .filter($"callerCount" === totalCallers) // All callers must agree

    // Apply merge logic to produce clean consensus fields
    aggregated
      .map { row =>
        val callers = row.getAs[scala.collection.Seq[String]]("callers")
        val filters = row.getAs[scala.collection.Seq[String]]("filters")
        val formats = row.getAs[scala.collection.Seq[String]]("formats")
        val tumors = row.getAs[scala.collection.Seq[String]]("tumors")
        val normals = row.getAs[scala.collection.Seq[String]]("normals")
        val callerCount = row.getAs[Long]("callerCount")
        val totalVotes = row.getAs[Double]("totalVotes")

        val (consensusInfo, consensusFormat, consensusTumor, consensusNormal) =
          mergeCallerData(
            callers,
            filters,
            formats,
            tumors,
            normals,
            callerCount,
            totalVotes
          )

        (
          row.getAs[String]("chrom"),
          row.getAs[Long]("pos"),
          row.getAs[String]("ref"),
          row.getAs[String]("alt"),
          callers.toSeq,
          callerCount.toInt,
          totalVotes,
          true, // passedThreshold
          consensusInfo,
          consensusFormat,
          consensusTumor,
          consensusNormal
        )
      }
      .toDF(
        "chrom",
        "pos",
        "ref",
        "alt",
        "callers",
        "callerCount",
        "totalVotes",
        "passedThreshold",
        "consensusInfo",
        "consensusFormat",
        "consensusTumor",
        "consensusNormal"
      )
  }

  private def applyVotingConsensus(
      spark: SparkSession,
      combinedVariants: DataFrame,
      config: ConsensusConfig
  ): DataFrame = {
    import spark.implicits._

    val aggregated = combinedVariants
      .groupBy("variantKey", "chrom", "pos", "ref", "alt")
      .agg(
        collect_list("caller").as("callers"),
        count("*").as("callerCount"),
        sum("weight").as("totalVotes"),
        collect_list("filter").as("filters"),
        collect_list("format").as("formats"),
        collect_list("tumor").as("tumors"),
        collect_list("normal").as("normals")
      )
      .filter($"totalVotes" >= config.minVotes) // Vote threshold

    // Apply merge logic to produce clean consensus fields
    aggregated
      .map { row =>
        val callers = row.getAs[scala.collection.Seq[String]]("callers")
        val filters = row.getAs[scala.collection.Seq[String]]("filters")
        val formats = row.getAs[scala.collection.Seq[String]]("formats")
        val tumors = row.getAs[scala.collection.Seq[String]]("tumors")
        val normals = row.getAs[scala.collection.Seq[String]]("normals")
        val callerCount = row.getAs[Long]("callerCount")
        val totalVotes = row.getAs[Double]("totalVotes")

        val (consensusInfo, consensusFormat, consensusTumor, consensusNormal) =
          mergeCallerData(
            callers,
            filters,
            formats,
            tumors,
            normals,
            callerCount,
            totalVotes
          )

        (
          row.getAs[String]("chrom"),
          row.getAs[Long]("pos"),
          row.getAs[String]("ref"),
          row.getAs[String]("alt"),
          callers.toSeq,
          callerCount.toInt,
          totalVotes,
          true, // passedThreshold
          consensusInfo,
          consensusFormat,
          consensusTumor,
          consensusNormal
        )
      }
      .toDF(
        "chrom",
        "pos",
        "ref",
        "alt",
        "callers",
        "callerCount",
        "totalVotes",
        "passedThreshold",
        "consensusInfo",
        "consensusFormat",
        "consensusTumor",
        "consensusNormal"
      )
  }

  private def writeVCF(
      outputPath: String,
      vcfLines: Array[String],
      config: ConsensusConfig,
      callers: Seq[String]
  ): Unit = {
    val pw = new java.io.PrintWriter(new File(outputPath))

    val tumorSampleName = config.getTumorSampleName

    try {
      // Write VCF header
      pw.println("##fileformat=VCFv4.2")
      pw.println(s"##source=SNVConsensusTool")
      pw.println(s"##consensusMode=${config.consensusMode}")

      if (config.consensusMode == "voting") {
        pw.println(s"##minVotes=${config.minVotes}")
      }

      // Universal FORMAT field definitions
      pw.println(
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
      )
      pw.println(
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">"
      )
      pw.println(
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles\">"
      )
      pw.println(
        "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction of alt allele\">"
      )

      // Consensus INFO field definitions
      pw.println(
        "##INFO=<ID=CALLERS,Number=.,Type=String,Description=\"Callers that called this variant\">"
      )
      pw.println(
        "##INFO=<ID=CALLER_COUNT,Number=1,Type=Integer,Description=\"Number of callers that called this variant\">"
      )
      pw.println(
        "##INFO=<ID=TOTAL_VOTES,Number=1,Type=Float,Description=\"Total weighted votes for this variant\">"
      )

      // Add dynamic caller filters
      callers.foreach { caller =>
        pw.println(
          s"""##INFO=<ID=${caller}_FILTER,Number=1,Type=String,Description="Filter status from ${caller}">"""
        )
      }

      // Column headers with proper sample names
      pw.println(
        s"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t$tumorSampleName\t${config.normalSampleName}"
      )

      // Write variants
      vcfLines.foreach(pw.println)

    } finally {
      pw.close()
    }
  }

  override def main(args: Array[String]): Unit = {

    val task = args(0)
    val taskArgs = args.drop(1)

    val spark = SparkSession
      .builder()
      .appName(s"SNVConsensus-$task")
      .master("local[*]")
      .getOrCreate()

    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "process"     => runProcess(spark, taskArgs)
        case "postprocess" => runPostprocess(spark, taskArgs)
        case _             =>
          System.err.println(s"Unknown task: $task")
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"SNVConsensus Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def runProcess(spark: SparkSession, args: Array[String]): Unit = {
    val config = parseConfig(args)
    process(spark, config)
  }

  private def runPostprocess(spark: SparkSession, args: Array[String]): Unit = {
    val config = parseConfig(args)
    postprocess(spark, config)
  }

  private def parseConfig(args: Array[String]): ConsensusConfig = {
    if (args.length < 3) {
      System.err.println(
        "Usage: <inputDir> <outputBaseDir> <consensusMode> [callerWeights] [minVotes] [normalSampleName]"
      )
      System.err.println(
        "  inputDir: Directory containing VCFs (e.g., /output/SNVcallingResults/P1/S1/)"
      )
      System.err.println(
        "  outputBaseDir: Base output directory (e.g., /output)"
      )
      System.err.println("  consensusMode: 'intersection' or 'voting'")
      System.err.println(
        "  callerWeights: For voting mode, format 'caller1:1.0,caller2:2.0'"
      )
      System.err.println(
        "  minVotes: For voting mode, minimum weighted votes (default 2.0)"
      )
      System.err.println(
        "  normalSampleName: Name of the normal sample in VCFs (default 'NORMAL')"
      )
      sys.exit(1)
    }

    val inputDir = args(0)
    val outputBaseDir = args(1)
    val consensusMode = args(2)

    // Extract patient and sample ID from directory path
    val (patientId, sampleId) = extractPatientSampleFromDir(inputDir)
    println(s"Extracted patient ID: $patientId, sample ID: $sampleId")

    if (consensusMode == "voting") {
      val weightsMap = if (args.length > 3 && args(3).nonEmpty) {
        args(3)
          .split(",")
          .map { pair =>
            val Array(caller, weight) = pair.split(":")
            caller -> weight.toDouble
          }
          .toMap
      } else {
        Map.empty[String, Double]
      }

      val mv = if (args.length > 4) args(4).toInt else 2
      val normalSample = if (args.length > 5) args(5) else "NORMAL"

      ConsensusConfig(
        inputDir = inputDir,
        outputBaseDir = outputBaseDir,
        patientId = patientId,
        sampleId = sampleId,
        consensusMode = consensusMode,
        minVotes = mv,
        callerWeights = weightsMap,
        normalSampleName = normalSample
      )
    } else { // intersection mode
      val normalSample =
        if (args.length > 3) args(3)
        else "NORMAL" // For intersection, normalSampleName would be args(3)

      ConsensusConfig(
        inputDir = inputDir,
        outputBaseDir = outputBaseDir,
        patientId = patientId,
        sampleId = sampleId,
        consensusMode = consensusMode,
        minVotes = 1,
        callerWeights = Map.empty[String, Double],
        normalSampleName = normalSample
      )
    }
  }
}
