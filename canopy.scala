package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame, Row}
import org.apache.spark.sql.functions._
import org.apache.spark.sql.types._
import java.io.{File, PrintWriter}

import pipeline.traits.UnifiedTool
import pipeline.config.CanopyConfig

object CanopyTool extends UnifiedTool[CanopyConfig] {


  override def preprocess(
      spark: SparkSession,
      config: CanopyConfig
  ): Unit = {
    import spark.implicits._

    // Determine which Canopy sampling function to target
    val mode = (config.clustered, config.cnaInclude) match {
      case (false, true)  => "canopy.sample"
      case (false, false) => "canopy.sample.nocna"
      case (true, true)   => "canopy.sample.cluster"
      case (true, false)  => "canopy.sample.cluster.nocna"
    }

    println("\n=== Canopy Preprocessing ===")
    println(s"[INFO] Target function:  $mode")
    println(s"[INFO] Clustered:        ${config.clustered}")
    println(s"[INFO] CNA included:     ${config.cnaInclude}")
    println(s"[INFO] Output dir:       ${config.outputDir}")


    val (snvDF, sampleNames) = if (config.clustered) {
      parseSnvFromClusterFile(spark, config)
    } else {
      parseSnvFromVcf(spark, config)
    }

    println(s"[INFO] SNV rows: ${snvDF.count()}")
    println(s"[INFO] Samples:  ${sampleNames.mkString(", ")}")

    val mutationIds = snvDF
      .select("mutation_id")
      .distinct()
      .orderBy("mutation_id")
      .collect()
      .map(_.getString(0))

    println(s"[INFO] Unique mutations: ${mutationIds.length}")

    val rMatrix = buildMatrix(spark, snvDF, mutationIds, sampleNames, "alt_counts")
    val xMatrix = buildMatrix(spark, snvDF, mutationIds, sampleNames, "total_depth")

    val cnaResult = if (config.cnaInclude) {
      Some(processCna(spark, config, snvDF, mutationIds, sampleNames))
    } else {
      None
    }

    val snaCluster = if (config.clustered) {
      Some(extractClusterAssignments(spark, snvDF, mutationIds))
    } else {
      None
    }

    val outputDir = new File(config.outputDir)
    if (!outputDir.exists()) outputDir.mkdirs()

    writeMatrix(rMatrix, mutationIds, sampleNames,
      new File(outputDir, "R.tsv").getAbsolutePath)
    writeMatrix(xMatrix, mutationIds, sampleNames,
      new File(outputDir, "X.tsv").getAbsolutePath)

    cnaResult.foreach { cna =>
      writeMatrix(cna.wmMatrix, cna.regionLabels, sampleNames,
        new File(outputDir, "WM.tsv").getAbsolutePath)
      writeMatrix(cna.wmSmallMatrix, cna.regionLabels, sampleNames,
        new File(outputDir, "Wm.tsv").getAbsolutePath)
      writeMatrix(cna.epsilonMMatrix, cna.regionLabels, sampleNames,
        new File(outputDir, "epsilonM.tsv").getAbsolutePath)
      writeMatrix(cna.epsilonmMatrix, cna.regionLabels, sampleNames,
        new File(outputDir, "epsilonm.tsv").getAbsolutePath)
      writeMatrix(cna.cMatrix, cna.regionLabels, cna.regionLabels,
        new File(outputDir, "C.tsv").getAbsolutePath)
      writeMatrix(cna.yMatrix, mutationIds, cna.regionLabels,
        new File(outputDir, "Y.tsv").getAbsolutePath)
    }

    snaCluster.foreach { cluster =>
      writeVector(cluster, mutationIds,
        new File(outputDir, "sna_cluster.tsv").getAbsolutePath)
    }

    writeParams(config, mode, mutationIds.length, sampleNames.length,
      cnaResult.map(_.regionLabels.length).getOrElse(0),
      new File(outputDir, "canopy_params.tsv").getAbsolutePath)

    println(s"\n=== Canopy Preprocessing Complete (mode: $mode) ===")
    println(s"[INFO] Output directory: ${outputDir.getAbsolutePath}")
  }

  private def parseSnvFromVcf(
      spark: SparkSession,
      config: CanopyConfig
  ): (DataFrame, Array[String]) = {
    import spark.implicits._

    val snvFile = config.snvFile.getOrElse(
      throw new RuntimeException("--snv-include is required when --clustered is not set")
    )
    val vcfFile = new File(snvFile)
    if (!vcfFile.exists()) {
      throw new RuntimeException(s"SNV VCF file not found: $snvFile")
    }
    println(s"[INFO] Reading SNV VCF: ${vcfFile.getAbsolutePath}")

    val vcfLines = spark.sparkContext.textFile(vcfFile.getAbsolutePath)

    val headerLine = vcfLines
      .filter(_.startsWith("#CHROM"))
      .first()
    val headerFields = headerLine.split("\t")
    val sampleNames = headerFields.drop(9)
    println(s"[INFO] Found ${sampleNames.length} samples in VCF: ${sampleNames.mkString(", ")}")

    val sampleNamesBroadcast = spark.sparkContext.broadcast(sampleNames)

    val snvRows = vcfLines
      .filter(line => !line.startsWith("#") && line.trim.nonEmpty)
      .flatMap { line =>
        val fields = line.split("\t")
        if (fields.length < 10) {
          Iterator.empty
        } else {
          val chrom = fields(0)
          val pos = fields(1).toLong
          val ref = fields(3)
          val formatKeys = fields(8)
          val samples = sampleNamesBroadcast.value

          val formatParts = formatKeys.split(":")
          val adIdx = formatParts.indexOf("AD")

          if (adIdx < 0) {
            Iterator.empty
          } else {
            samples.zipWithIndex.flatMap { case (sampleName, sIdx) =>
              val sampleCol = 9 + sIdx
              if (sampleCol < fields.length) {
                val sampleValues = fields(sampleCol).split(":")
                if (adIdx < sampleValues.length && sampleValues(adIdx) != ".") {
                  val adParts = sampleValues(adIdx).split(",")
                  if (adParts.length >= 2) {
                    val refCounts = try { adParts(0).toInt } catch { case _: Exception => 0 }
                    val altCounts = try { adParts(1).toInt } catch { case _: Exception => 0 }
                    val mutationId = s"${chrom}_$pos"
                    val totalDepth = refCounts + altCounts
                    Some((mutationId, sampleName, chrom, pos, refCounts, altCounts, totalDepth))
                  } else None
                } else None
              } else None
            }.toIterator
          }
        }
      }

    val snvDF = spark
      .createDataFrame(snvRows)
      .toDF("mutation_id", "sample_id", "chrom", "pos", "ref_counts", "alt_counts", "total_depth")

    (snvDF, sampleNames)
  }

  private def parseSnvFromClusterFile(
      spark: SparkSession,
      config: CanopyConfig
  ): (DataFrame, Array[String]) = {
    import spark.implicits._

    val clusterFilePath = config.clusterFile.getOrElse(
      throw new RuntimeException("--cluster-file is required when --clustered is set")
    )
    val clusterFile = new File(clusterFilePath)
    if (!clusterFile.exists()) {
      throw new RuntimeException(s"Cluster file not found: $clusterFilePath")
    }
    println(s"[INFO] Reading PyClone-VI postprocessed TSV: ${clusterFile.getAbsolutePath}")

    val clusterDF = spark.read
      .option("header", "true")
      .option("delimiter", "\t")
      .option("inferSchema", "true")
      .csv(clusterFile.getAbsolutePath)

    println(s"[INFO] Cluster file rows: ${clusterDF.count()}")
    println(s"[INFO] Cluster file columns: ${clusterDF.columns.mkString(", ")}")

    val snvDF = clusterDF
      .withColumn("ref_counts", col("ref_counts").cast("int"))
      .withColumn("alt_counts", col("alt_counts").cast("int"))
      .withColumn("total_depth", (col("ref_counts") + col("alt_counts")).cast("int"))
      .withColumn("major_cn", col("major_cn").cast("int"))
      .withColumn("minor_cn", col("minor_cn").cast("int"))
      .withColumn("cluster_id", col("cluster_id").cast("int"))

    // Extract chr and pos from mutation_id (format: chr11_18137295)
    val snvWithPos = snvDF
      .withColumn("chrom", regexp_extract($"mutation_id", """^(chr?\w+)_(\d+)$""", 1))
      .withColumn("pos", regexp_extract($"mutation_id", """^(chr?\w+)_(\d+)$""", 2).cast("long"))

    val sampleNames = snvWithPos
      .select("sample_id")
      .distinct()
      .orderBy("sample_id")
      .collect()
      .map(_.getString(0))

    (snvWithPos, sampleNames)
  }

  private def buildMatrix(
      spark: SparkSession,
      snvDF: DataFrame,
      mutationIds: Array[String],
      sampleNames: Array[String],
      valueColumn: String
  ): Array[Array[Int]] = {

    val dataMap = snvDF
      .select("mutation_id", "sample_id", valueColumn)
      .collect()
      .map { row =>
        val mutId = row.getString(0)
        val sampleId = row.getString(1)
        val value = if (row.isNullAt(2)) 0 else row.getAs[Number](2).intValue()
        (mutId, sampleId) -> value
      }
      .toMap

    // Build matrix: rows = mutations, cols = samples
    mutationIds.map { mutId =>
      sampleNames.map { sampleId =>
        dataMap.getOrElse((mutId, sampleId), 0)
      }
    }
  }

  case class CnaResult(
      wmMatrix: Array[Array[Int]],       // WM: major CN (regions × samples)
      wmSmallMatrix: Array[Array[Int]],  // Wm: minor CN (regions × samples)
      epsilonMMatrix: Array[Array[Double]], // std dev of WM
      epsilonmMatrix: Array[Array[Double]], // std dev of Wm
      cMatrix: Array[Array[Int]],        // C: region overlap matrix
      yMatrix: Array[Array[Int]],        // Y: mutation-region overlap
      regionLabels: Array[String]        // labels for CNA regions
  )

  private def processCna(
      spark: SparkSession,
      config: CanopyConfig,
      snvDF: DataFrame,
      mutationIds: Array[String],
      sampleNames: Array[String]
  ): CnaResult = {
    import spark.implicits._

    if (config.clustered && config.cnaFiles.isEmpty) {
      // Derive CNA from the postprocessed cluster file columns
      return processCnaFromClusterFile(spark, config, snvDF, mutationIds, sampleNames)
    }

    println(s"[INFO] Reading ${config.cnaFiles.size} CNA file(s)...")

    val cnaDFs = config.cnaFiles.map { cnaFilePath =>
      val cnaFile = new File(cnaFilePath)
      if (!cnaFile.exists()) {
        throw new RuntimeException(s"CNA file not found: $cnaFilePath")
      }
      println(s"[INFO] Reading CNA file: ${cnaFile.getAbsolutePath}")
      spark.read
        .option("header", "true")
        .option("delimiter", "\t")
        .option("inferSchema", "true")
        .csv(cnaFile.getAbsolutePath)
    }

    val cnaDF = cnaDFs.reduce(_ union _)
    println(s"[INFO] Merged CNA rows: ${cnaDF.count()}")

    val cnaNormalized = cnaDF
      .withColumn("cna_chrom", col("chrom"))
      .withColumn("cna_sample", col("sample"))
      .withColumn("cna_start", col("start").cast("long"))
      .withColumn("cna_end", col("end").cast("long"))
      .withColumn("major_cn", col("major").cast("int"))
      .withColumn("minor_cn", col("minor").cast("int"))


    val allRegions = cnaNormalized
      .select("cna_chrom", "cna_start", "cna_end")
      .distinct()
      .orderBy("cna_chrom", "cna_start")
      .collect()
      .map { row =>
        (row.getString(0), row.getLong(1), row.getLong(2))
      }

    val regionLabels = allRegions.map { case (chrom, start, end) =>
      s"${chrom}:${start}-${end}"
    }

    println(s"[INFO] Unified CNA regions: ${allRegions.length}")


    val cnaLookup = cnaNormalized
      .select("cna_chrom", "cna_start", "cna_end", "cna_sample", "major_cn", "minor_cn")
      .collect()
      .map { row =>
        val key = (row.getString(0), row.getLong(1), row.getLong(2), row.getString(3))
        val major = if (row.isNullAt(4)) 1 else row.getInt(4)
        val minor = if (row.isNullAt(5)) 1 else row.getInt(5)
        key -> (major, minor)
      }
      .toMap

    val wmMatrix = allRegions.map { case (chrom, start, end) =>
      sampleNames.map { sample =>
        cnaLookup.getOrElse((chrom, start, end, sample), (1, 1))._1
      }
    }

    val wmSmallMatrix = allRegions.map { case (chrom, start, end) =>
      sampleNames.map { sample =>
        cnaLookup.getOrElse((chrom, start, end, sample), (1, 1))._2
      }
    }

    // ── epsilonM and epsilonm: fixed std dev ──
    val epsilon = config.epsilonDefault
    val epsilonMMatrix = wmMatrix.map(_.map(_ => epsilon))
    val epsilonmMatrix = wmSmallMatrix.map(_.map(_ => epsilon))

    val nRegions = allRegions.length
    val cMatrix = Array.tabulate(nRegions, nRegions) { (i, j) =>
      if (i == j) 1 else 0
    }

    val mutationPositions = snvDF
      .select("mutation_id", "chrom", "pos")
      .distinct()
      .collect()
      .map { row =>
        val mutId = row.getString(0)
        val chrom = row.getString(1)
        val pos = row.getAs[Number](2).longValue()
        (mutId, chrom, pos)
      }

    val mutPosMap = mutationPositions.map { case (mutId, chrom, pos) =>
      mutId -> (chrom, pos)
    }.toMap

    val yMatrix = mutationIds.map { mutId =>
      val (mutChrom, mutPos) = mutPosMap.getOrElse(mutId, ("", 0L))
      allRegions.map { case (regChrom, regStart, regEnd) =>
        if (mutChrom == regChrom && mutPos >= regStart && mutPos <= regEnd) 1
        else 0
      }
    }

    CnaResult(
      wmMatrix = wmMatrix,
      wmSmallMatrix = wmSmallMatrix,
      epsilonMMatrix = epsilonMMatrix,
      epsilonmMatrix = epsilonmMatrix,
      cMatrix = cMatrix,
      yMatrix = yMatrix,
      regionLabels = regionLabels
    )
  }

  private def processCnaFromClusterFile(
      spark: SparkSession,
      config: CanopyConfig,
      snvDF: DataFrame,
      mutationIds: Array[String],
      sampleNames: Array[String]
  ): CnaResult = {
    import spark.implicits._

    println("[INFO] Deriving CNA regions from PyClone-VI postprocessed data...")

    // Strategy: use distinct (major_cn, minor_cn) groups per mutation
    // Since we don't have exact CNA boundaries, we treat each unique CNA state as a region
    val cnaPerMutation = snvDF
      .select("mutation_id", "sample_id", "chrom", "pos", "major_cn", "minor_cn")
      .distinct()

    // Find unique CNA states across all mutations and samples
    // Group by (chrom, major_cn, minor_cn) to define CNA regions
    val uniqueCnaStates = cnaPerMutation
      .select("chrom", "major_cn", "minor_cn")
      .distinct()
      .orderBy("chrom", "major_cn", "minor_cn")
      .collect()
      .map { row =>
        (row.getString(0), row.getInt(1), row.getInt(2))
      }
      // De-duplicate by just (major, minor) since Canopy regions are abstract
      .groupBy { case (_, major, minor) => (major, minor) }
      .map(_._2.head)
      .toArray
      .sortBy { case (chrom, major, minor) => (chrom, major, minor) }

    val regionLabels = uniqueCnaStates.zipWithIndex.map { case ((chrom, major, minor), idx) =>
      s"region_${idx}_${chrom}_${major}_${minor}"
    }

    println(s"[INFO] Derived ${uniqueCnaStates.length} CNA region(s) from cluster file")

    // Build WM and Wm matrices (regions × samples)
    val wmMatrix = uniqueCnaStates.map { case (_, major, _) =>
      sampleNames.map(_ => major)
    }
    val wmSmallMatrix = uniqueCnaStates.map { case (_, _, minor) =>
      sampleNames.map(_ => minor)
    }

    val epsilon = config.epsilonDefault
    val epsilonMMatrix = wmMatrix.map(_.map(_ => epsilon))
    val epsilonmMatrix = wmSmallMatrix.map(_.map(_ => epsilon))

    val nRegions = uniqueCnaStates.length
    val cMatrix = Array.tabulate(nRegions, nRegions) { (i, j) =>
      if (i == j) 1 else 0
    }

    // Y matrix: map each mutation to its CNA region
    val mutCnaMap = cnaPerMutation
      .collect()
      .map { row =>
        val mutId = row.getString(0)
        val major = row.getInt(4)
        val minor = row.getInt(5)
        mutId -> (major, minor)
      }
      .toMap

    val yMatrix = mutationIds.map { mutId =>
      val (mutMajor, mutMinor) = mutCnaMap.getOrElse(mutId, (1, 1))
      uniqueCnaStates.map { case (_, regMajor, regMinor) =>
        if (mutMajor == regMajor && mutMinor == regMinor) 1 else 0
      }
    }

    CnaResult(
      wmMatrix = wmMatrix,
      wmSmallMatrix = wmSmallMatrix,
      epsilonMMatrix = epsilonMMatrix,
      epsilonmMatrix = epsilonmMatrix,
      cMatrix = cMatrix,
      yMatrix = yMatrix,
      regionLabels = regionLabels
    )
  }

  private def extractClusterAssignments(
      spark: SparkSession,
      snvDF: DataFrame,
      mutationIds: Array[String]
  ): Array[Int] = {
    import spark.implicits._

    // cluster_id is shared across all samples for a mutation, take first sample's value
    val clusterMap = snvDF
      .select("mutation_id", "cluster_id")
      .distinct()
      .collect()
      .map { row =>
        val mutId = row.getString(0)
        val clusterId = if (row.isNullAt(1)) 0 else row.getAs[Number](1).intValue()
        mutId -> clusterId
      }
      .toMap

    mutationIds.map { mutId =>
      clusterMap.getOrElse(mutId, 0)
    }
  }


  /** Write a matrix (rows × cols) as a TSV with row and column headers */
  private def writeMatrix(
      matrix: Array[Array[Int]],
      rowLabels: Array[String],
      colLabels: Array[String],
      outputPath: String
  ): Unit = {
    val pw = new PrintWriter(new File(outputPath))
    try {
      // Header row (tab-separated column labels with leading tab for row-label column)
      pw.println("\t" + colLabels.mkString("\t"))
      // Data rows
      matrix.zip(rowLabels).foreach { case (row, label) =>
        pw.println(label + "\t" + row.mkString("\t"))
      }
    } finally {
      pw.close()
    }
    println(s"[INFO] Wrote matrix (${matrix.length} × ${matrix.headOption.map(_.length).getOrElse(0)}) to: $outputPath")
  }

  /** Write a Double matrix as TSV with row and column headers */
  private def writeMatrix(
      matrix: Array[Array[Double]],
      rowLabels: Array[String],
      colLabels: Array[String],
      outputPath: String
  ): Unit = {
    val pw = new PrintWriter(new File(outputPath))
    try {
      pw.println("\t" + colLabels.mkString("\t"))
      matrix.zip(rowLabels).foreach { case (row, label) =>
        pw.println(label + "\t" + row.map(v => f"$v%.6f").mkString("\t"))
      }
    } finally {
      pw.close()
    }
    println(s"[INFO] Wrote matrix (${matrix.length} × ${matrix.headOption.map(_.length).getOrElse(0)}) to: $outputPath")
  }

  /** Write a vector as a single-column TSV with row labels */
  private def writeVector(
      values: Array[Int],
      labels: Array[String],
      outputPath: String
  ): Unit = {
    val pw = new PrintWriter(new File(outputPath))
    try {
      pw.println("mutation_id\tsna_cluster")
      values.zip(labels).foreach { case (value, label) =>
        pw.println(s"$label\t$value")
      }
    } finally {
      pw.close()
    }
    println(s"[INFO] Wrote cluster vector (${values.length} entries) to: $outputPath")
  }

  /** Write parameters file for the R runner script */
  private def writeParams(
      config: CanopyConfig,
      mode: String,
      nMutations: Int,
      nSamples: Int,
      nRegions: Int,
      outputPath: String
  ): Unit = {
    val pw = new PrintWriter(new File(outputPath))
    try {
      pw.println("parameter\tvalue")
      pw.println(s"mode\t$mode")
      pw.println(s"projectname\t${config.projectName}")
      pw.println(s"K_min\t${config.kMin}")
      pw.println(s"K_max\t${config.kMax}")
      pw.println(s"numchain\t${config.numChain}")
      pw.println(s"cell_line\t${config.cellLine}")
      pw.println(s"n_mutations\t$nMutations")
      pw.println(s"n_samples\t$nSamples")
      pw.println(s"n_cna_regions\t$nRegions")
      pw.println(s"clustered\t${config.clustered}")
      pw.println(s"cna_included\t${config.cnaInclude}")
    } finally {
      pw.close()
    }
    println(s"[INFO] Wrote parameters to: $outputPath")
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
      .appName(s"Canopy-$task")
      .master("local[*]")
      .getOrCreate()

    val config = buildConfig(taskArgs)
    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "preprocess" => preprocess(spark, config)
        case _ =>
          System.err.println(
            s"Unknown task: $task. Currently supported: 'preprocess'"
          )
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"Canopy Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def buildConfig(args: Array[String]): CanopyConfig = {
    var output: Option[String] = None
    var snvFile: Option[String] = None
    var clusterFile: Option[String] = None
    var cnaFiles: Seq[String] = Seq()
    var clustered: Boolean = false
    var projectName: String = "canopy_project"
    var kMin: Int = 3
    var kMax: Int = 5
    var numChain: Int = 15
    var cellLine: Boolean = false
    var epsilonDefault: Double = 0.01

    var i = 0
    while (i < args.length) {
      args(i) match {
        case "--output" =>
          output = Some(args(i + 1))
          i += 2
        case "--snv-include" =>
          snvFile = Some(args(i + 1))
          i += 2
        case "--cluster-file" =>
          clusterFile = Some(args(i + 1))
          i += 2
        case "--cna-include" =>
          cnaFiles = args(i + 1).split(",").map(_.trim).toSeq
          i += 2
        case "--clustered" =>
          clustered = true
          i += 1
        case "--project-name" =>
          projectName = args(i + 1)
          i += 2
        case "--k-min" =>
          kMin = args(i + 1).toInt
          i += 2
        case "--k-max" =>
          kMax = args(i + 1).toInt
          i += 2
        case "--num-chain" =>
          numChain = args(i + 1).toInt
          i += 2
        case "--cell-line" =>
          cellLine = true
          i += 1
        case "--epsilon" =>
          epsilonDefault = args(i + 1).toDouble
          i += 2
        case arg =>
          System.err.println(s"Unknown argument: $arg")
          i += 1
      }
    }

    // Validation
    if (output.isEmpty) {
      System.err.println("Usage: preprocess [options]")
      System.err.println("Required options:")
      System.err.println("  --output <path>              Output directory for Canopy input files")
      System.err.println("")
      System.err.println("SNV Input (one of):")
      System.err.println("  --snv-include <path>         Multisample VCF with AD field (non-clustered)")
      System.err.println("  --cluster-file <path>        PyClone-VI postprocessed TSV (clustered)")
      System.err.println("")
      System.err.println("Optional:")
      System.err.println("  --cna-include <path1,path2>  Per-sample CNA TSVs (comma-separated)")
      System.err.println("  --clustered                  Flag: SNAs are pre-clustered")
      System.err.println("  --project-name <name>        Project name (default: canopy_project)")
      System.err.println("  --k-min <int>                Min subclones (default: 3)")
      System.err.println("  --k-max <int>                Max subclones (default: 5)")
      System.err.println("  --num-chain <int>            Number of MCMC chains (default: 15)")
      System.err.println("  --cell-line                  Flag: cell line mode")
      System.err.println("  --epsilon <double>           Default epsilon for CNA std dev (default: 0.01)")
      sys.exit(1)
    }

    if (!clustered && snvFile.isEmpty) {
      System.err.println("ERROR: --snv-include is required when --clustered is not set")
      sys.exit(1)
    }
    if (clustered && clusterFile.isEmpty) {
      System.err.println("ERROR: --cluster-file is required when --clustered is set")
      sys.exit(1)
    }

    CanopyConfig(
      outputDir = output.get,
      snvFile = snvFile,
      clusterFile = clusterFile,
      cnaFiles = cnaFiles,
      cnaInclude = cnaFiles.nonEmpty,
      clustered = clustered,
      projectName = projectName,
      kMin = kMin,
      kMax = kMax,
      numChain = numChain,
      cellLine = cellLine,
      epsilonDefault = epsilonDefault
    )
  }
}
