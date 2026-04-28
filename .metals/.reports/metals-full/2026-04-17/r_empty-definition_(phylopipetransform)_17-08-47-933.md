error id: file:///C:/Users/splhak/Desktop/phyloPipeTransform/pyclone-vi.scala:
file:///C:/Users/splhak/Desktop/phyloPipeTransform/pyclone-vi.scala
empty definition using pc, found symbol in pc: 
empty definition using semanticdb
empty definition using fallback
non-local guesses:
	 -org/apache/spark/sql/functions/altCounts.
	 -org/apache/spark/sql/functions/altCounts#
	 -org/apache/spark/sql/functions/altCounts().
	 -spark/implicits/altCounts.
	 -spark/implicits/altCounts#
	 -spark/implicits/altCounts().
	 -altCounts.
	 -altCounts#
	 -altCounts().
	 -scala/Predef.altCounts.
	 -scala/Predef.altCounts#
	 -scala/Predef.altCounts().
offset: 24167
uri: file:///C:/Users/splhak/Desktop/phyloPipeTransform/pyclone-vi.scala
text:
```scala
package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataFrame}
import org.apache.spark.sql.functions._
import breeze.stats.distributions.{Binomial, Gaussian}
import scala.math.{sqrt, abs, pow}
import java.io.File

import org.apache.spark.sql.Row

import pipeline.traits.UnifiedTool
import pipeline.config.PycloneViConfig

object PycloneViTool extends UnifiedTool[PycloneViConfig] {

  type CpVector = Map[String, Double]

  case class ClusterVectorInfo(
      cpVector: CpVector,
      meanProb: Double,
      size: Long,
      meanMajorCn: Double,
      meanMinorCn: Double,
      meanVaf: Double,
      stdVaf: Double
  ) {
    def meanCp: Double =
      if (cpVector.isEmpty) 0.0 else cpVector.values.sum / cpVector.size

    def psi(nRef: Double): Double =
      meanProb * (size.toDouble / (size.toDouble + nRef))
  }

  def cpVectorDistance(a: CpVector, b: CpVector): Double = {
    val allSamples = (a.keySet ++ b.keySet).toSeq.sorted
    val sumSqDiffs = allSamples.map { s =>
      val va = a.getOrElse(s, 0.0)
      val vb = b.getOrElse(s, 0.0)
      math.pow(va - vb, 2)
    }.sum
    math.sqrt(sumSqDiffs)
  }

  def cpVectorDistanceNormalized(a: CpVector, b: CpVector): Double = {
    val allSamples = (a.keySet ++ b.keySet).toSeq
    if (allSamples.isEmpty) return 0.0
    cpVectorDistance(a, b) / math.sqrt(allSamples.size.toDouble)
  }

  def isUpwardCompatible(
      source: CpVector,
      target: CpVector,
      tolerance: Double = 0.05
  ): Boolean = {
    val allSamples = (source.keySet ++ target.keySet).toSeq
    allSamples.forall { s =>
      val vs = source.getOrElse(s, 0.0)
      val vt = target.getOrElse(s, 0.0)
      vt >= (vs - tolerance)
    }
  }

  /** Format a CpVector as a compact string for logging */
  def formatCpVector(v: CpVector): String = {
    val sorted = v.toSeq.sortBy(_._1)
    sorted.map { case (s, cp) => f"$s:$cp%.3f" }.mkString("[", ", ", "]")
  }

  override def preprocess(
      spark: SparkSession,
      config: PycloneViConfig
  ): Unit = {
    import spark.implicits._

    println("\n=== PyClone-VI Preprocessing ===")

    // --- Validate required inputs ---
    val snvFile = config.snvInputFile.getOrElse(
      throw new RuntimeException("--snv-file is required for preprocess")
    )
    val cnaFiles = config.cnaInputFiles
    if (cnaFiles.isEmpty) {
      throw new RuntimeException(
        "--cna-files is required for preprocess (comma-separated list of CNA files)"
      )
    }
    val outputDir = config.outputDir

    println(s"[INFO] SNV File: $snvFile")
    println(s"[INFO] CNA Files (${cnaFiles.size}): ${cnaFiles.mkString(", ")}")
    println(s"[INFO] Output Dir: $outputDir")

    // --- 1. Read annotation VCF and extract sample names + per-sample AD ---
    val vcfFile = new File(snvFile)
    if (!vcfFile.exists()) {
      throw new RuntimeException(s"SNV VCF file not found: $snvFile")
    }

    println(s"[INFO] Reading SNV VCF: ${vcfFile.getAbsolutePath}")

    // Parse VCF header to get sample names
    val vcfLines = spark.sparkContext.textFile(vcfFile.getAbsolutePath)
    val headerLine = vcfLines
      .filter(_.startsWith("#CHROM"))
      .first()

    val headerFields = headerLine.split("\t")
    // Standard VCF: #CHROM POS ID REF ALT QUAL FILTER INFO FORMAT sample1 sample2 ...
    val sampleNames = headerFields.drop(9) // Everything after FORMAT
    println(
      s"[INFO] Found ${sampleNames.length} samples in VCF: ${sampleNames.mkString(", ")}"
    )

    // Parse VCF data lines into per-sample rows
    val sampleNamesBroadcast = spark.sparkContext.broadcast(sampleNames)

    val snvRows = vcfLines
      .filter(line => !line.startsWith("#") && line.trim.nonEmpty)
      .flatMap { line =>
        val fields = line.split("\t")
        if (fields.length < 10) {
          Iterator.empty
        } else {
          val chrom = fields(0) // e.g. "chr1"
          val pos = fields(1).toLong
          val ref = fields(3)
          val alt = fields(4)
          val formatKeys = fields(8) // e.g. "GT:PL:DP:AD"
          val samples = sampleNamesBroadcast.value

          // Find the AD index within FORMAT
          val formatParts = formatKeys.split(":")
          val adIdx = formatParts.indexOf("AD")

          if (adIdx < 0) {
            Iterator.empty // No AD field, skip
          } else {
            // For each sample, extract ref_counts and alt_counts from AD
            samples.zipWithIndex.flatMap { case (sampleName, sIdx) =>
              val sampleCol = 9 + sIdx
              if (sampleCol < fields.length) {
                val sampleValues = fields(sampleCol).split(":")
                if (adIdx < sampleValues.length && sampleValues(adIdx) != ".") {
                  val adParts = sampleValues(adIdx).split(",")
                  if (adParts.length >= 2) {
                    val refCounts = try { adParts(0).toInt }
                    catch { case _: Exception => 0 }
                    val altCounts = try { adParts(1).toInt }
                    catch { case _: Exception => 0 }
                    // mutation_id format: chr:pos:ref
                    val mutationId = s"$chrom:$pos:$ref"
                    Some(
                      (mutationId, sampleName, chrom, pos, refCounts, altCounts)
                    )
                  } else None
                } else None
              } else None
            }.toIterator
          }
        }
      }

    val snvDF = spark
      .createDataFrame(snvRows)
      .toDF(
        "mutation_id",
        "sample_id",
        "chrom",
        "pos",
        "ref_counts",
        "alt_counts"
      )

    println(s"[INFO] Parsed ${snvDF.count()} SNV-sample rows from VCF")

    // --- 2. Read and merge CNA TSVs (union of all provided files) ---
    val cnaDFs = cnaFiles.map { cnaFilePath =>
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

    // Union all CNA DataFrames
    val cnaDF = cnaDFs.reduce(_ union _)
    println(
      s"[INFO] Merged ${cnaFiles.size} CNA file(s) into ${cnaDF.count()} total rows"
    )

    // CNA columns: chrom, sample, start, end, major, minor, total, purity
    // Normalize chrom: ensure both have "chr" prefix for matching
    val cnaNormalized = cnaDF
      .withColumnRenamed("sample", "cna_sample")
      .withColumnRenamed("chrom", "cna_chrom")
      .withColumn("cna_start", col("start").cast("long"))
      .withColumn("cna_end", col("end").cast("long"))
      .withColumn("major_cn", col("major").cast("int"))
      .withColumn("minor_cn", col("minor").cast("int"))
      .withColumn("tumour_content", col("purity").cast("double"))

    val cnaSamples = cnaNormalized
      .select("cna_sample")
      .distinct()
      .collect()
      .map(_.getString(0))
    println(s"[INFO] CNA samples: ${cnaSamples.mkString(", ")}")
    println(s"[INFO] CNA segments: ${cnaNormalized.count()}")

    val joined = snvDF
      .join(
        cnaNormalized,
        snvDF("sample_id") === cnaNormalized("cna_sample") &&
          snvDF("chrom") === cnaNormalized("cna_chrom") &&
          snvDF("pos") >= cnaNormalized("cna_start") &&
          snvDF("pos") <= cnaNormalized("cna_end"),
        "inner"
      )

    println(s"[INFO] Joined SNV-CNA rows: ${joined.count()}")

    val pycloneInput = joined
      .select(
        col("mutation_id"),
        col("sample_id"),
        col("ref_counts"),
        col("alt_counts"),
        lit(2).alias("normal_cn"),
        col("minor_cn"),
        col("major_cn"),
        col("tumour_content")
      )
      .orderBy("mutation_id", "sample_id")

    println(s"[INFO] PyClone-VI input rows: ${pycloneInput.count()}")

    val outputFile = new File(outputDir)
    val parentDir = outputFile.getParentFile
    if (parentDir != null && !parentDir.exists()) {
      parentDir.mkdirs()
    }

    val tempOutputPath = s"${outputDir}_TEMP"
    val finalOutputPath = s"$outputDir"

    pycloneInput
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
        println(s"[INFO] PyClone-VI input TSV written to: $finalOutputPath")
      case None =>
        throw new RuntimeException(
          s"Failed to find part file in Spark output: $tempOutputPath"
        )
    }

    println("=== PyClone-VI Preprocessing Complete ===")
  }

  private def deleteDirectory(dir: File): Unit = {
    if (dir.isDirectory) {
      val files = dir.listFiles()
      if (files != null) files.foreach(deleteDirectory)
    }
    dir.delete()
  }

  override def postprocess(
      spark: SparkSession,
      config: PycloneViConfig
  ): Unit = {
    import spark.implicits._

    // Use config parameters
    val P_THRESH = config.pThresh
    val BASE_CCF_SEP = config.baseCcfSep
    val CNA_PENALTY_FACTOR = config.cnaPenaltyFactor
    val pycloneInputFile = config.pycloneInputFile.getOrElse(
      throw new RuntimeException("--pyclone-input is required for postprocess")
    )
    val pycloneOutputFile = config.pycloneOutputFile.getOrElse(
      throw new RuntimeException("--pyclone-output is required for postprocess")
    )
    val outputDir = config.outputDir
    val driverGenes = config.driverGenes
    val VAF_SENSITIVITY = config.vafSensitivity
    val MIN_CLUSTER_SIZE_PERCENT = config.minClusterSizePercent
    val annotationFileOpt = config.annotationFile

    // N_REF will be calculated after loading data (1% of total SNV count)
    // unless explicitly provided in config

    def cleanupSparkOutput(
        sparkOutputFolder: String,
        finalOutputFilePath: String
    ): Unit = {
      val sparkDir = new File(sparkOutputFolder)

      val partFileOption = sparkDir
        .listFiles()
        .find(_.getName.startsWith("part-"))

      partFileOption match {
        case Some(partFile) =>
          val sourcePath = partFile.toPath
          val destPath = java.nio.file.Paths.get(finalOutputFilePath)

          try {
            println(s"Moving file from $sourcePath to $destPath")
            if (destPath.getParent != null) {
              java.nio.file.Files.createDirectories(destPath.getParent)
            }
            java.nio.file.Files.move(
              sourcePath,
              destPath,
              java.nio.file.StandardCopyOption.REPLACE_EXISTING
            )
            println(s"Final CSV saved as: $finalOutputFilePath")
          } catch {
            case e: Exception =>
              System.err.println(s"ERROR: Failed to move file: ${e.getMessage}")
              e.printStackTrace()
          }

          try {
            deleteRecursively(sparkDir)
          } catch {
            case e: Exception =>
              System.err.println(
                s"ERROR: Failed to delete clean up directory: ${e.getMessage}"
              )
          }

        case None =>
          System.err.println(
            s"ERROR: Could not find a 'part-' file in Spark output directory: $sparkOutputFolder"
          )
      }
    }

    def deleteRecursively(file: File): Unit = {
      if (file.isDirectory) {
        val files = file.listFiles()
        if (files != null) files.foreach(deleteRecursively)
      }
      file.delete()
    }

    def calculateClusterStatsDisplay(df: DataFrame): DataFrame = {
      df.groupBy("cluster_id")
        .agg(
          mean("cp").alias("mean_cp"),
          mean("cluster_assignment_prob").alias("mean_prob"),
          count("cp").alias("size"),
          mean("major_cn").alias("mean_major_cn"),
          mean("minor_cn").alias("mean_minor_cn"),
          mean("expected_vaf").alias("mean_vaf"),
          stddev("expected_vaf").alias("std_vaf")
        )
    }

    def calculateClusterVectorStats(
        df: DataFrame
    ): Map[Int, ClusterVectorInfo] = {
      import spark.implicits._

      // Per cluster, per sample: compute mean CP
      val perSampleCp = df
        .groupBy("cluster_id", "sample_id")
        .agg(mean("cp").alias("sample_mean_cp"))
        .collect()

      val cpVectors: Map[Int, CpVector] = perSampleCp
        .groupBy(_.getAs[Int]("cluster_id"))
        .map { case (cId, rows) =>
          cId -> rows
            .map(r =>
              r.getAs[String]("sample_id") -> r.getAs[Double]("sample_mean_cp")
            )
            .toMap
        }

      val globalStats = df
        .groupBy("cluster_id")
        .agg(
          mean("cluster_assignment_prob").alias("mean_prob"),
          count("*").alias("size"),
          mean("major_cn").alias("mean_major_cn"),
          mean("minor_cn").alias("mean_minor_cn"),
          mean("expected_vaf").alias("mean_vaf"),
          stddev("expected_vaf").alias("std_vaf")
        )
        .collect()
        .map(r => r.getAs[Int]("cluster_id") -> r)
        .toMap

      cpVectors.keys.map { cId =>
        val gRow = globalStats(cId)
        val stdVafVal =
          if (gRow.isNullAt(gRow.fieldIndex("std_vaf"))) 0.0
          else gRow.getAs[Double]("std_vaf")

        cId -> ClusterVectorInfo(
          cpVector = cpVectors(cId),
          meanProb = gRow.getAs[Double]("mean_prob"),
          size = gRow.getAs[Long]("size"),
          meanMajorCn = gRow.getAs[Double]("mean_major_cn"),
          meanMinorCn = gRow.getAs[Double]("mean_minor_cn"),
          meanVaf = gRow.getAs[Double]("mean_vaf"),
          stdVaf = stdVafVal
        )
      }.toMap
    }

    def getVafOverlap(
        mu1: Double,
        sigma1: Double,
        mu2: Double,
        sigma2: Double
    ): Double = {
      if (
        sigma1 == 0 || sigma2 == 0 || java.lang.Double
          .isNaN(sigma1) || java.lang.Double.isNaN(sigma2)
      ) {
        return 0.5
      }
      val avgSigma = (sigma1 + sigma2) / 2.0
      implicit val randBasis: breeze.stats.distributions.RandBasis =
        breeze.stats.distributions.RandBasis.withSeed(0)
      val gaussian = Gaussian(0, 1)
      val z = -abs(mu1 - mu2) / (2.0 * avgSigma)
      2.0 * gaussian.cdf(z)
    }

    def hybridMergeClusters(
        df: DataFrame,
        nRef: Double
    ): (DataFrame, Boolean) = {
      if (df.isEmpty) {
        println("Input DataFrame is empty.")
        return (df, false)
      }

      val initialStats = calculateClusterVectorStats(df)

      println("\n--- Initial Cluster CP Vectors ---")
      initialStats.toSeq.sortBy(_._1).foreach { case (cId, info) =>
        println(
          f"    Cluster $cId: Size=${info.size}, MeanCP=${info.meanCp}%.3f, Vector=${formatCpVector(info.cpVector)}"
        )
      }

      val totalMutations = df.count()
      val sizeThreshold = totalMutations * MIN_CLUSTER_SIZE_PERCENT
      println(
        s"\n--- Starting Small Cluster Pruning (Threshold: $sizeThreshold) ---"
      )

      val smallClusters = initialStats
        .filter { case (_, info) => info.size < sizeThreshold }
        .keys
        .toSeq

      val preMergeMap = scala.collection.mutable.Map[Int, Int]()

      if (smallClusters.nonEmpty) {
        println(
          s"[INFO] Found ${smallClusters.size} small clusters to prune: ${smallClusters.mkString(", ")}"
        )
        val largeClusters =
          initialStats.keys.toSeq.filterNot(smallClusters.contains)

        if (largeClusters.nonEmpty) {
          smallClusters.foreach { sId =>
            val sInfo = initialStats(sId)
            val sVec = sInfo.cpVector

            val validTargets = largeClusters.filter { tId =>
              isUpwardCompatible(sVec, initialStats(tId).cpVector)
            }

            val targetsToConsider =
              if (validTargets.nonEmpty) validTargets else largeClusters

            val bestTarget = targetsToConsider.minBy { tId =>
              cpVectorDistanceNormalized(sVec, initialStats(tId).cpVector)
            }

            preMergeMap(sId) = bestTarget
            val note = if (validTargets.isEmpty) " [Force Nearest]" else ""
            val dist = cpVectorDistanceNormalized(
              sVec,
              initialStats(bestTarget).cpVector
            )
            println(
              s"    [PRUNE] Cluster $sId (Size=${sInfo.size}, CP=${formatCpVector(sVec)}) -> $bestTarget (CP=${formatCpVector(initialStats(bestTarget).cpVector)}, dist=${f"$dist%.3f"})$note"
            )
          }
        } else {
          println(
            "[WARN] No large clusters found to merge into. Skipping pruning."
          )
        }
      } else {
        println("[INFO] No small clusters found.")
      }

      val dfAfterPruning = if (preMergeMap.nonEmpty) {
        val preMergeMapBroadcast =
          spark.sparkContext.broadcast(preMergeMap.toMap)
        val applyPreMerge =
          udf((cId: Int) => preMergeMapBroadcast.value.getOrElse(cId, cId))
        df.withColumn("cluster_id", applyPreMerge($"cluster_id"))
      } else {
        df
      }

      // --- Recompute vector stats after pruning ---
      val clusterStats = calculateClusterVectorStats(dfAfterPruning)

      val sortedClusters = clusterStats.keys.toSeq
        .sortBy(id => clusterStats(id).psi(nRef))

      println(
        s"\n--- Starting Stability-Based Merge (N_REF=$nRef, CNA_PENALTY=$CNA_PENALTY_FACTOR) ---"
      )
      println("    Post-pruning cluster vectors:")
      sortedClusters.foreach { cId =>
        val info = clusterStats(cId)
        println(
          f"    Cluster $cId: Psi=${info.psi(nRef)}%.3f, Size=${info.size}, Vector=${formatCpVector(info.cpVector)}"
        )
      }

      var hasMerged = false
      val mergeMap = scala.collection.mutable.Map[Int, Int]()

      // Iterate through clusters, sorted by Stability (lowest Psi first)
      sortedClusters.foreach { cIdSource =>
        val sourceInfo = clusterStats(cIdSource)
        val psiSource = sourceInfo.psi(nRef)
        val nSource = sourceInfo.size.toDouble

        // Find Targets: Clusters with HIGHER Psi
        val higherPsiTargets = sortedClusters.filter { cIdTarget =>
          clusterStats(cIdTarget).psi(nRef) > psiSource
        }

        if (higherPsiTargets.nonEmpty) {

          // Calculate thresholds based on SOURCE cluster size
          val sizeDifference = scala.math.max(0.0, nSource - nRef)
          val sizeFactor =
            if (nSource == 0) 1.0
            else 1.0 / sqrt(1.0 + (sizeDifference / nRef))

          var bestTargetId: Option[Int] = None
          var minDistance = Double.PositiveInfinity
          var bestPenalty = 1.0

          higherPsiTargets.foreach { cIdTarget =>
            val targetInfo = clusterStats(cIdTarget)

            // Vector distance (normalized Euclidean)
            val distance = cpVectorDistanceNormalized(
              sourceInfo.cpVector,
              targetInfo.cpVector
            )

            if (distance < minDistance) {
              // Calculate CNA Penalty
              val cnaDist = sqrt(
                pow(sourceInfo.meanMajorCn - targetInfo.meanMajorCn, 2) +
                  pow(sourceInfo.meanMinorCn - targetInfo.meanMinorCn, 2)
              )
              val currentPenalty =
                1.0 / (1.0 + CNA_PENALTY_FACTOR * cnaDist)

              minDistance = distance
              bestTargetId = Some(cIdTarget)
              bestPenalty = currentPenalty
            }
          }

          // Check if Best match adheres to isolation threshold
          bestTargetId match {
            case Some(targetId) =>
              val targetInfo = clusterStats(targetId)

              // VAF Overlap Factor (kept scalar for now)
              val vafOverlap = getVafOverlap(
                sourceInfo.meanVaf,
                sourceInfo.stdVaf,
                targetInfo.meanVaf,
                targetInfo.stdVaf
              )
              val vafFactor = pow(vafOverlap, VAF_SENSITIVITY)

              val weightedIsolationThreshold =
                BASE_CCF_SEP * sizeFactor * bestPenalty * vafFactor

              if (minDistance < weightedIsolationThreshold) {
                mergeMap(cIdSource) = targetId
                hasMerged = true
                println(
                  s"[MERGE] Cluster $cIdSource (Psi=${f"$psiSource%.3f"}) -> $targetId (Psi=${f"${targetInfo.psi(nRef)}%.3f"})"
                )
                println(
                  f"    Stats: N=${nSource.toInt}, VecDist=$minDistance%.3f, CNA_factor=$bestPenalty%.2f"
                )
                println(
                  f"    Vectors: ${formatCpVector(sourceInfo.cpVector)} vs ${formatCpVector(targetInfo.cpVector)}"
                )
                println(
                  f"    Result: $minDistance%.3f < $weightedIsolationThreshold%.3f (Threshold)"
                )
              }
            case None => // Valid
          }
        }
      }

      if (!hasMerged) {
        println("\n[INFO] No clusters were merged.")
        return (df, false)
      }

      // Chain Resolution (Flattening)
      // If A -> B and B -> C, then A -> C
      val finalMergeMap = mergeMap.keys.map { sourceId =>
        var currentId = sourceId
        var path = List(sourceId)
        var resolved = false

        while (mergeMap.contains(currentId) && !resolved) {
          val nextId = mergeMap(currentId)
          if (path.contains(nextId)) {
            println(
              s"[WARN] Cycle detected for $sourceId. Stopping at $currentId"
            )
            resolved = true
          } else {
            currentId = nextId
            path = path :+ currentId
          }
        }
        sourceId -> currentId
      }.toMap

      // Combine Pre-Merge and Stability Merge maps
      // If A -> B (Pre) and B -> C (Stab), then A -> C
      val combinedMergeMap = (preMergeMap.keys ++ finalMergeMap.keys)
        .map { sourceId =>
          // First apply pre-merge
          val afterPre = preMergeMap.getOrElse(sourceId, sourceId)
          // Then apply stability merge
          val finalId = finalMergeMap.getOrElse(afterPre, afterPre)
          sourceId -> finalId
        }
        .toMap
        .filter { case (k, v) => k != v }

      println(
        s"\n[INFO] Resolved ${combinedMergeMap.size} merges after chain flattening (Pruning + Stability)."
      )

      val mergeMapBroadcast = spark.sparkContext.broadcast(combinedMergeMap)

      val applyMerge = udf((clusterId: Int) => {
        mergeMapBroadcast.value.getOrElse(clusterId, clusterId)
      })

      val finalDf = df.withColumn("cluster_id", applyMerge($"cluster_id"))

      // Print final vector stats
      val finalVecStats = calculateClusterVectorStats(finalDf)
      println("\n--- FINAL CLUSTER STATISTICS AFTER STABILITY MERGE ---")
      finalVecStats.toSeq.sortBy(_._1).foreach { case (cId, info) =>
        println(
          f"    Cluster $cId: Size=${info.size}, MeanCP=${info.meanCp}%.3f, Psi=${info.psi(nRef)}%.3f"
        )
        println(s"      Vector: ${formatCpVector(info.cpVector)}")
      }

      // Also show as table for quick scanning
      val finalDisplayStats = calculateClusterStatsDisplay(finalDf)
      finalDisplayStats.show(false)

      (finalDf, combinedMergeMap.nonEmpty)
    }

    def expectedVaf(
        m: Double,
        purity: Double,
        cp: Double,
        c: Double
    ): Double = {
      (purity * cp * m) / (purity * c + (1 - purity) * 2)
    }

    def computePosthocVaf(df: DataFrame): DataFrame = {
      implicit val randBasis: breeze.stats.distributions.RandBasis =
        breeze.stats.distributions.RandBasis.withSeed(0)

      val computeVafUDF = udf(
        (
            @@altCounts: Int,
            refCounts: Int,
            purity: Double,
            cp: Double,
            majorCn: Int,
            minorCn: Int
        ) => {
          val depth = refCounts + altCounts
          val c = majorCn + minorCn
          val mValues = 1 to c

          val prior = 1.0 / mValues.length

          val likelihoods = mValues.map { m =>
            val rho = expectedVaf(m.toDouble, purity, cp, c.toDouble)
            val binomDist = Binomial(depth, rho)
            m -> binomDist.probabilityOf(altCounts)
          }.toMap

          val totalLik = likelihoods.values.sum * prior
          val posteriors =
            likelihoods.mapValues(lik => (lik * prior) / totalLik)
          val mHat = posteriors.map { case (m, post) => m * post }.sum
          val vafHat = expectedVaf(mHat, purity, cp, c.toDouble)

          vafHat
        }
      )

      println("Computing VAF...")

      df.withColumn(
        "expected_vaf",
        computeVafUDF(
          $"alt_counts",
          $"ref_counts",
          $"tumour_content",
          $"cellular_prevalence",
          $"major_cn",
          $"minor_cn"
        )
      ).withColumnRenamed("tumour_content", "purity")
        .withColumnRenamed("cellular_prevalence", "cp")
    }

    def createMergeDfPyclone(): DataFrame = {
      val pcloneI = spark.read
        .option("header", "true")
        .option("delimiter", "\t")
        .csv(pycloneInputFile)

      val pcloneO = spark.read
        .option("header", "true")
        .option("delimiter", "\t")
        .csv(pycloneOutputFile)

      val mergeDf = pcloneI
        .join(pcloneO, Seq("mutation_id", "sample_id"))
        .select(
          $"mutation_id",
          $"sample_id",
          $"ref_counts".cast("int"),
          $"alt_counts".cast("int"),
          $"normal_cn".cast("int"),
          $"major_cn".cast("int"),
          $"minor_cn".cast("int"),
          $"cellular_prevalence".cast("double"),
          $"tumour_content".cast("double"),
          $"cluster_id".cast("int"),
          $"cluster_assignment_prob".cast("double")
        )
        .filter($"ref_counts" + $"alt_counts" > 0)

      val transformMutationId = udf((mutId: String) => {
        mutId.split(":").take(2).mkString("_")
      })

      mergeDf.withColumn("mutation_id", transformMutationId($"mutation_id"))
    }

    println("\n=== Processing PyClone-VI Data ===")

    // Step 1: Load and merge PyClone files
    val pycloneMergedBase = createMergeDfPyclone()

    def parseAnnotationVcf(): DataFrame = {
      val annoPath = annotationFileOpt.getOrElse(
        throw new RuntimeException(
          "--annotation-file is required for postprocess"
        )
      )
      val vcfLines = spark.sparkContext.textFile(annoPath)
      val driverGenesBroadcast = spark.sparkContext.broadcast(driverGenes.toSet)

      val annoRows = vcfLines
        .filter(line => !line.startsWith("#") && line.trim.nonEmpty)
        .flatMap { line =>
          val fields = line.split("\t")
          if (fields.length < 8) Iterator.empty
          else {
            val chrom = fields(0)
            val pos = fields(1)
            val info = fields(7)

            val mutationId = s"${chrom}_$pos"

            val infoPairs = info
              .split(";")
              .map { kv =>
                val idx = kv.indexOf("=")
                if (idx > 0) (kv.substring(0, idx), kv.substring(idx + 1))
                else (kv, "")
              }
              .toMap

            val geneName = infoPairs.getOrElse("Gene.refGene", ".")
            val funcRefGene = infoPairs.getOrElse("Func.refGene", ".")

            val isDriver =
              if (
                geneName != "." && geneName
                  .split(",|\\\\x3b")
                  .exists(driverGenesBroadcast.value.contains)
              ) "TRUE"
              else "FALSE"
            val validRegion =
              if (
                funcRefGene == "exonic" || funcRefGene == "splicing" || funcRefGene == "ncRNA_exonic" || funcRefGene == "ncRNA_splicing"
              ) "TRUE"
              else "FALSE"

            Some((mutationId, geneName, isDriver, validRegion))
          }
        }
      spark
        .createDataFrame(annoRows)
        .toDF("mutation_id", "gene_name", "is_driver", "is_valid_region")
        .dropDuplicates("mutation_id")
    }

    val annotationDF = parseAnnotationVcf()
    val pycloneMerged =
      pycloneMergedBase.join(annotationDF, Seq("mutation_id"), "left")
    // If a mutation is marked as driver but has a very low CP (<0.05), reclassify it as non-driver
    val pycloneMergedRemapped = pycloneMerged.withColumn(
      "is_driver",
      when(
        (col("is_driver") === "TRUE") && (col("cellular_prevalence") < 0.05),
        lit("FALSE")
      )
        .otherwise(col("is_driver"))
    )

    // Calculate N_REF as 1% of total SNV count, or use config override
    val totalSnvCount = pycloneMergedRemapped.count()
    val N_REF = config.nRef.getOrElse(totalSnvCount * 0.01)
    println(s"[INFO] Total SNV count: $totalSnvCount, N_REF: $N_REF")

    // Step 2: Compute VAF
    val pycloneVaf = computePosthocVaf(pycloneMergedRemapped)

    val extIndex = outputDir.lastIndexOf(".")
    val slashIndex =
      math.max(outputDir.lastIndexOf("/"), outputDir.lastIndexOf("\\"))
    val (basePath, ext) = if (extIndex > slashIndex && extIndex > 0) {
      (outputDir.substring(0, extIndex), outputDir.substring(extIndex))
    } else {
      (outputDir, ".tsv")
    }

    val tempOutputPathAnnotated = s"${basePath}_non-merged_TEMP"
    val finalOutputAnnotated = s"${basePath}_non-merged$ext"

    pycloneVaf
      .coalesce(1)
      .write
      .mode("overwrite")
      .option("header", "true")
      .option("delimiter", "\t")
      .csv(tempOutputPathAnnotated)

    cleanupSparkOutput(tempOutputPathAnnotated, finalOutputAnnotated)

    // Step 5: Apply Hybrid Merge to PyClone-VI Data
    println("\n=== Applying Hybrid Merge to PyClone-VI Data ===")
    val (annotatedPycloneMerged, wasMerged) =
      hybridMergeClusters(pycloneVaf, N_REF)

    // Step 6: Save merged results only if merging occurred and perform cleanup
    if (wasMerged) {
      val tempOutputPathMerged = s"${basePath}_merged_TEMP"
      val finalOutputMerged = s"${basePath}_merged$ext"

      annotatedPycloneMerged
        .coalesce(1)
        .write
        .mode("overwrite")
        .option("header", "true")
        .option("delimiter", "\t")
        .csv(tempOutputPathMerged)

      cleanupSparkOutput(tempOutputPathMerged, finalOutputMerged)

    } else {
      println("[INFO] No merging occurred. Skipping merged output file.")
    }

    println("\n=== PyClone-VI Post-processing Complete ===")
  }

  override def main(args: Array[String]): Unit = {
    if (args.isEmpty) {
      System.err.println("Usage: <task> [options]")
      System.err.println("Tasks: preprocess, postprocess")
      System.exit(1)
    }
    val task = args(0)
    val taskArgs = args.drop(1)

    val spark = SparkSession
      .builder()
      .appName(s"PycloneVi-$task")
      .master("local[*]")
      .getOrCreate()

    val config = buildConfig(taskArgs)
    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "preprocess" => preprocess(spark, config)
        case "process"    =>
          println(
            "[INFO] PyClone-VI process step uses CLI tool directly. Skipping."
          )
        case "postprocess" => postprocess(spark, config)
        case _             =>
          System.err.println(
            s"Unknown task: $task. Use 'preprocess', 'process', or 'postprocess'"
          )
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"PyClone-VI Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def buildConfig(args: Array[String]): PycloneViConfig = {
    // Parse command line arguments
    // Usage: [--output path] [--pyclone-input path] [--snv-file path] [--cna-file path]
    //        [--p-thresh val] [--base-ccf-sep val] [--n-ref val] [--cna-penalty-factor val]

    if (args.length < 1) {
      System.err.println("Usage: <task> --output <path> [options]")
      System.err.println("Options:")
      System.err.println("  --output <path>        Output directory or file path (required)")
      System.err.println(
        "  --pyclone-input <path>     PyClone-VI input TSV (required for postprocess)"
      )
      System.err.println(
        "  --pyclone-output <path>    PyClone-VI results TSV (required for postprocess)"
      )
      System.err.println("  --snv-file <path>          SNV input VCF file path")
      System.err.println(
        "  --cna-files <path1,path2>  CNA input TSV file paths (comma-separated)"
      )
      System.err.println(
        "  --annotation-file <path>   Annotation VCF file path (required for postprocess)"
      )
      System.err.println(
        "  --p-thresh <double>        Probability threshold (default: 0.5)"
      )
      System.err.println(
        "  --base-ccf-sep <double>    Base CCF separation (default: 0.15)"
      )
      System.err.println(
        "  --n-ref <double>           Reference size (default: 300.0)"
      )
      System.err.println(
        "  --cna-penalty-factor <double>  CNA penalty factor (default: 0.5)"
      )
      System.err.println(
        "  --vaf-sensitivity <double>     VAF Sensitivity (default: 1.0)"
      )
      System.err.println(
        "  --min-cluster-size-percent <double> Min Check (default: 0.005)"
      )
      sys.exit(1)
    }

    var outputDirOpt: Option[String] = None

    // Parse optional arguments
    var pycloneInputFile: Option[String] = None
    var pycloneOutputFile: Option[String] = None
    var snvInputFile: Option[String] = None
    var cnaInputFiles: Seq[String] = Seq()
    var annotationFile: Option[String] = None

    var pThresh: Double = 0.5
    var baseCcfSep: Double = 0.15
    var nRef: Option[Double] = None
    var cnaPenaltyFactor: Double = 0.5
    var vafSensitivity: Double = 1.0
    var minClusterSizePercent: Double = 0.002

    var i = 0
    while (i < args.length) {
      args(i) match {
        case "--output" =>
          outputDirOpt = Some(args(i + 1))
          i += 2
        case "--pyclone-input" =>
          pycloneInputFile = Some(args(i + 1))
          i += 2
        case "--pyclone-output" =>
          pycloneOutputFile = Some(args(i + 1))
          i += 2
        case "--snv-file" =>
          snvInputFile = Some(args(i + 1))
          i += 2
        case "--cna-file" | "--cna-files" =>
          cnaInputFiles = args(i + 1).split(",").map(_.trim).toSeq
          i += 2
        case "--annotation-file" =>
          annotationFile = Some(args(i + 1))
          i += 2
        case "--p-thresh" =>
          pThresh = args(i + 1).toDouble
          i += 2
        case "--base-ccf-sep" =>
          baseCcfSep = args(i + 1).toDouble
          i += 2
        case "--n-ref" =>
          nRef = Some(args(i + 1).toDouble)
          i += 2
        case "--cna-penalty-factor" =>
          cnaPenaltyFactor = args(i + 1).toDouble
          i += 2
        case "--vaf-sensitivity" =>
          vafSensitivity = args(i + 1).toDouble
          i += 2
        case "--min-cluster-size-percent" =>
          minClusterSizePercent = args(i + 1).toDouble
          i += 2
        case arg =>
          System.err.println(s"Unknown argument: $arg")
          i += 1
      }
    }

    val outputDir = outputDirOpt.getOrElse(
      throw new RuntimeException("--output is a required argument")
    )

    PycloneViConfig(
      outputDir = outputDir,
      pycloneInputFile = pycloneInputFile,
      pycloneOutputFile = pycloneOutputFile,
      snvInputFile = snvInputFile,
      cnaInputFiles = cnaInputFiles,
      annotationFile = annotationFile,

      pThresh = pThresh,
      baseCcfSep = baseCcfSep,
      nRef = nRef,
      cnaPenaltyFactor = cnaPenaltyFactor,
      vafSensitivity = vafSensitivity,
      minClusterSizePercent = minClusterSizePercent
    )
  }
}

```


#### Short summary: 

empty definition using pc, found symbol in pc: 