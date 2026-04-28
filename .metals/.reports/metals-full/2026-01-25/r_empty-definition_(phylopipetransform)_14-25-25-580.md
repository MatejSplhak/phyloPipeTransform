error id: file:///C:/Users/splhak/Desktop/phyloPipeTransform/pyclone-vi.scala:org/apache/spark/sql/package.DataFrame#
file:///C:/Users/splhak/Desktop/phyloPipeTransform/pyclone-vi.scala
empty definition using pc, found symbol in pc: 
found definition using semanticdb; symbol org/apache/spark/sql/package.DataFrame#
empty definition using fallback
non-local guesses:

offset: 72
uri: file:///C:/Users/splhak/Desktop/phyloPipeTransform/pyclone-vi.scala
text:
```scala
package pipeline.tools

import org.apache.spark.sql.{SparkSession, DataF@@rame}
import org.apache.spark.sql.functions._
import breeze.stats.distributions.Binomial
import scala.math.{sqrt, abs, pow}
import java.io.File
import scala.sys.process._
import org.apache.spark.sql.Row

import pipeline.traits.UnifiedTool
import pipeline.config.PycloneViConfig

object PycloneViTool extends UnifiedTool[PycloneViConfig] {

  override def preprocess(
      spark: SparkSession,
      config: PycloneViConfig
  ): Unit = {
    // Placeholder for preprocessing logic
    // This will prepare input files for PyClone-VI CLI execution
    println("[INFO] PyClone-VI preprocess - Not yet implemented")
    println(
      s"[INFO] SNV Input Dir: ${config.snvInputDir.getOrElse("Not specified")}"
    )
    println(
      s"[INFO] CNA Input Dir: ${config.cnaInputDir.getOrElse("Not specified")}"
    )
    println(
      s"[INFO] Annotation Input Dir: ${config.annotationInputDir.getOrElse("Not specified")}"
    )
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
    val pycloneDir = config.pycloneDir
    val outputDir = config.outputDir
    val driverGenes = config.driverGenes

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
          val partFilePath = partFile.getAbsolutePath
          // 2. Move the specific file and rename it
          val moveCommand = Seq("mv", partFilePath, finalOutputFilePath)
          println(s"Executing move command: ${moveCommand.mkString(" ")}")

          // Check execution status
          val moveResult = moveCommand.!
          if (moveResult != 0) {
            System.err.println(
              s"ERROR: mv command failed with exit code $moveResult"
            )
            // Attempt cleanup even if move fails, but log the error
          }
          // 3. Clean up the temporary directory created by Spark
          val cleanupCommand = Seq("rm", "-rf", sparkOutputFolder)
          cleanupCommand.!
          println(s"Final CSV saved as: $finalOutputFilePath")
        case None =>
          System.err.println(
            s"ERROR: Could not find a 'part-' file in Spark output directory: $sparkOutputFolder"
          )
      }
    }

    def calculateClusterStats(df: DataFrame): DataFrame = {
      df.groupBy("cluster_id")
        .agg(
          mean("cp").alias("mean_cp"),
          mean("cluster_assignment_prob").alias("mean_prob"),
          count("cp").alias("size"),
          mean("major_cn").alias("mean_major_cn"),
          mean("minor_cn").alias("mean_minor_cn")
        )
    }

    def hybridMergeClusters(
        df: DataFrame,
        nRef: Double
    ): (DataFrame, Boolean) = {
      if (df.isEmpty) {
        println("Input DataFrame is empty.")
        return (df, false)
      }

      val stats = calculateClusterStats(df)

      // Calculate Psi (Stability Score)
      // Psi = P * (N / (N + N_REF))
      val statsWithPsi = stats
        .collect()
        .map { row =>
          val cId = row.getAs[Int]("cluster_id")
          val meanProb = row.getAs[Double]("mean_prob")
          val n = row.getAs[Long]("size")
          val cp = row.getAs[Double]("mean_cp")
          val cnMajor = row.getAs[Double]("mean_major_cn")
          val cnMinor = row.getAs[Double]("mean_minor_cn")

          val psi = meanProb * (n.toDouble / (n.toDouble + nRef))

          cId -> Map(
            "mean_prob" -> meanProb,
            "mean_cp" -> cp,
            "size" -> n.toDouble,
            "mean_major_cn" -> cnMajor,
            "mean_minor_cn" -> cnMinor,
            "psi" -> psi
          )
        }
        .toMap

      val sortedClusters =
        statsWithPsi.keys.toSeq.sortBy(id => statsWithPsi(id)("psi"))

      println(
        s"\n--- Starting Stability-Based Merge (N_REF=$nRef, CNA_PENALTY=$CNA_PENALTY_FACTOR) ---"
      )

      var hasMerged = false
      val mergeMap = scala.collection.mutable.Map[Int, Int]()

      // Iterate through clusters, sorted by Stability (lowest to highest)
      sortedClusters.foreach { cIdSource =>
        val sourceStats = statsWithPsi(cIdSource)
        val psiSource = sourceStats("psi")
        val cpSource = sourceStats("mean_cp")
        val nSource = sourceStats("size")

        // Find Targets: Clusters with HIGHER Psi
        val higherPsiTargets = sortedClusters.filter { cIdTarget =>
          statsWithPsi(cIdTarget)("psi") > psiSource
        }

        if (higherPsiTargets.nonEmpty) {

          // Calculate thresholds based on SOURCE cluster size
          val sizeDifference = scala.math.max(0.0, nSource - nRef)
          val sizeFactor =
            if (nSource == 0) 1.0 else 1.0 / sqrt(1.0 + (sizeDifference / nRef))

          var bestTargetId: Option[Int] = None
          var minDistance = Double.PositiveInfinity
          var bestPenalty = 1.0

          higherPsiTargets.foreach { cIdTarget =>
            val targetStats = statsWithPsi(cIdTarget)
            val cpTarget = targetStats("mean_cp")

            val distance = abs(cpSource - cpTarget)

            if (distance < minDistance) {
              // Calculate CNA Penalty
              val cnMajorS = sourceStats("mean_major_cn")
              val cnMinorS = sourceStats("mean_minor_cn")
              val cnMajorT = targetStats("mean_major_cn")
              val cnMinorT = targetStats("mean_minor_cn")

              val cnaDist =
                sqrt(pow(cnMajorS - cnMajorT, 2) + pow(cnMinorS - cnMinorT, 2))
              val currentPenalty = 1.0 / (1.0 + CNA_PENALTY_FACTOR * cnaDist)

              if (distance < minDistance) { // Redundant check but safe
                minDistance = distance
                bestTargetId = Some(cIdTarget)
                bestPenalty = currentPenalty
              }
            }
          }

          // Check if Best match adheres to isolation threshold
          bestTargetId match {
            case Some(targetId) =>
              val weightedIsolationThreshold =
                BASE_CCF_SEP * sizeFactor * bestPenalty

              if (minDistance < weightedIsolationThreshold) {
                mergeMap(cIdSource) = targetId
                hasMerged = true
                println(
                  s"[MERGE] Cluster $cIdSource (Psi=${f"$psiSource%.3f"}) -> $targetId (Psi=${f"${statsWithPsi(targetId)("psi")}%.3f"})"
                )
                println(
                  f"    Stats: N=${nSource.toInt}, CP_dist=$minDistance%.3f, CNA_factor=$bestPenalty%.2f"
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

      println(
        s"\n[INFO] Resolved ${finalMergeMap.size} merges after chain flattening."
      )

      val mergeMapBroadcast = spark.sparkContext.broadcast(finalMergeMap)

      val applyMerge = udf((clusterId: Int) => {
        mergeMapBroadcast.value.getOrElse(clusterId, clusterId)
      })

      val finalDf = df.withColumn("cluster_id", applyMerge($"cluster_id"))

      val finalStats = calculateClusterStats(finalDf)
      println("\n--- FINAL CLUSTER STATISTICS AFTER STABILITY MERGE ---")
      finalStats.show(false)

      (finalDf, true)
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
            altCounts: Int,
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
      val inputFiles = new java.io.File(pycloneDir)
        .listFiles()
        .filter(_.getName.endsWith("input.tsv"))
      val outputFiles = new java.io.File(pycloneDir)
        .listFiles()
        .filter(_.getName.endsWith("results.tsv"))

      if (inputFiles.isEmpty || outputFiles.isEmpty) {
        throw new RuntimeException("PyClone input or output files not found")
      }

      val pcloneI = spark.read
        .option("header", "true")
        .option("delimiter", "\t")
        .csv(inputFiles.head.getAbsolutePath)

      val pcloneO = spark.read
        .option("header", "true")
        .option("delimiter", "\t")
        .csv(outputFiles.head.getAbsolutePath)

      val mergeDf = pcloneI
        .join(pcloneO, Seq("mutation_id"))
        .select(
          $"mutation_id",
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

      val transformMutationId = udf((mutId: String) => {
        mutId.split(":").take(2).mkString("_")
      })

      mergeDf.withColumn("mutation_id", transformMutationId($"mutation_id"))
    }

    println("\n=== Processing PyClone-VI Data ===")

    // Step 1: Load and merge PyClone files
    val pycloneMerged = createMergeDfPyclone()

    // Calculate N_REF as 1% of total SNV count, or use config override
    val totalSnvCount = pycloneMerged.count()
    val N_REF = config.nRef.getOrElse(totalSnvCount * 0.01)
    println(s"[INFO] Total SNV count: $totalSnvCount, N_REF: $N_REF")

    // Step 2: Compute VAF
    val pycloneVaf = computePosthocVaf(pycloneMerged)

    val tempOutputPathAnnotated =
      s"$outputDir/annotated_vaf_results_pyclone-vi_TEMP" // Use TEMP name
    val finalOutputAnnotated =
      s"$outputDir/annotated_vaf_results_pyclone-vi.csv"

    pycloneVaf
      .coalesce(1)
      .write
      .mode("overwrite")
      .option("header", "true")
      .csv(tempOutputPathAnnotated)

    cleanupSparkOutput(tempOutputPathAnnotated, finalOutputAnnotated)

    // Step 5: Apply Hybrid Merge to PyClone-VI Data
    println("\n=== Applying Hybrid Merge to PyClone-VI Data ===")
    val (annotatedPycloneMerged, wasMerged) =
      hybridMergeClusters(pycloneVaf, N_REF)

    // Step 6: Save merged results only if merging occurred and perform cleanup
    if (wasMerged) {
      val tempOutputPathMerged =
        s"$outputDir/annotated_vaf_results_pyclone-vi-merged_TEMP"
      val finalOutputMerged =
        s"$outputDir/annotated_vaf_results_pyclone-vi-merged.csv"

      annotatedPycloneMerged
        .coalesce(1)
        .write
        .mode("overwrite")
        .option("header", "true")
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
    // Usage: pycloneDir outputDir [--snv-dir path] [--cna-dir path] [--annotation-dir path]
    //        [--p-thresh val] [--base-ccf-sep val] [--n-ref val] [--cna-penalty-factor val]

    if (args.length < 2) {
      System.err.println("Usage: <task> pycloneDir outputDir [options]")
      System.err.println("Options:")
      System.err.println("  --snv-dir <path>           SNV input folder path")
      System.err.println("  --cna-dir <path>           CNA input folder path")
      System.err.println(
        "  --annotation-dir <path>    Annotation input folder path"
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
      sys.exit(1)
    }

    val pycloneDir = args(0)
    val outputDir = args(1)
    val optionalArgs = args.drop(2)

    // Parse optional arguments
    var snvInputDir: Option[String] = None
    var cnaInputDir: Option[String] = None
    var annotationInputDir: Option[String] = None
    var pThresh: Double = 0.5
    var baseCcfSep: Double = 0.15
    var nRef: Option[Double] = None
    var cnaPenaltyFactor: Double = 0.5

    var i = 0
    while (i < optionalArgs.length) {
      optionalArgs(i) match {
        case "--snv-dir" =>
          snvInputDir = Some(optionalArgs(i + 1))
          i += 2
        case "--cna-dir" =>
          cnaInputDir = Some(optionalArgs(i + 1))
          i += 2
        case "--annotation-dir" =>
          annotationInputDir = Some(optionalArgs(i + 1))
          i += 2
        case "--p-thresh" =>
          pThresh = optionalArgs(i + 1).toDouble
          i += 2
        case "--base-ccf-sep" =>
          baseCcfSep = optionalArgs(i + 1).toDouble
          i += 2
        case "--n-ref" =>
          nRef = Some(optionalArgs(i + 1).toDouble)
          i += 2
        case "--cna-penalty-factor" =>
          cnaPenaltyFactor = optionalArgs(i + 1).toDouble
          i += 2
        case arg =>
          System.err.println(s"Unknown argument: $arg")
          i += 1
      }
    }

    PycloneViConfig(
      pycloneDir = pycloneDir,
      outputDir = outputDir,
      snvInputDir = snvInputDir,
      cnaInputDir = cnaInputDir,
      annotationInputDir = annotationInputDir,
      pThresh = pThresh,
      baseCcfSep = baseCcfSep,
      nRef = nRef,
      cnaPenaltyFactor = cnaPenaltyFactor
    )
  }
}

```


#### Short summary: 

empty definition using pc, found symbol in pc: 