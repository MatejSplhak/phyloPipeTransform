import org.apache.spark.sql.{SparkSession, DataFrame}
import org.apache.spark.sql.functions._
import breeze.stats.distributions.Binomial
import scala.math.{sqrt, abs, pow}
import java.io.File
import scala.sys.process._
import org.apache.spark.sql.Row

object PostProcessClipp {
  
  def postprocess(
    spark: SparkSession,
    clippDir: String,
    outputDir: String = ".",
    driverGenes: Seq[String] = Seq(
      "BRAF", "NRAS", "NF1", "PTEN", "CDKN2A", "TP53",
      "KIT", "EGFR", "PDGFRA", "GNAQ", "GNA11", "CTNNB1", "MAP2K1"
    )
  ): Unit = {
    import spark.implicits._

    def cleanupSparkOutput(sparkOutputFolder: String, finalOutputFilePath: String): Unit = {
      val sparkDir = new File(sparkOutputFolder)
      
      // 1. Find the actual 'part-' file within the Spark output directory
      val partFileOption = sparkDir.listFiles()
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
              System.err.println(s"ERROR: mv command failed with exit code $moveResult")
              // Attempt cleanup even if move fails, but log the error
          }
          // 3. Clean up the temporary directory created by Spark
          val cleanupCommand = Seq("rm", "-rf", sparkOutputFolder)
          cleanupCommand.! 
          println(s"Final CSV saved as: $finalOutputFilePath")
        case None =>
          System.err.println(s"ERROR: Could not find a 'part-' file in Spark output directory: $sparkOutputFolder")
      }
    }
    def expectedVaf(m: Double, purity: Double, cp: Double, c: Double): Double = {
      (purity * cp * m) / (purity * c + (1 - purity) * 2)
    }
    
    def computePosthocVaf(df: DataFrame): DataFrame = {
      implicit val randBasis: breeze.stats.distributions.RandBasis = breeze.stats.distributions.RandBasis.withSeed(0)
      
      val computeVafUDF = udf((altCounts: Int, refCounts: Int, purity: Double, 
                               cp: Double, majorCn: Int, minorCn: Int) => {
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
        val posteriors = likelihoods.mapValues(lik => (lik * prior) / totalLik)
        val mHat = posteriors.map { case (m, post) => m * post }.sum
        val vafHat = expectedVaf(mHat, purity, cp, c.toDouble)
        
        vafHat
      })
      
      println("Computing VAF...")
      
      df.withColumn("expected_vaf", 
        computeVafUDF($"alt_counts", $"ref_counts", $"tumour_content", 
                      $"cellular_prevalence", $"major_cn", $"minor_cn"))
        .withColumnRenamed("tumour_content", "purity")
        .withColumnRenamed("cellular_prevalence", "cp")
    }
    
    def createMergeDfClipp(): DataFrame = {
      val files = new java.io.File(clippDir).listFiles()
      
      val maPath = files.filter(_.getName.matches("mutation_assignments_lam.*\\.txt")).head.getAbsolutePath
      val ssPath = files.filter(_.getName.matches("subclonal_structure_lam.*\\.txt")).head.getAbsolutePath
      val snvPath = files.filter(_.getName.endsWith(".snv.txt")).head.getAbsolutePath
      val cnaPath = files.filter(_.getName.endsWith(".cna.txt")).head.getAbsolutePath
      val purityPath = files.filter(_.getName.endsWith(".purity.txt")).head.getAbsolutePath
      
      val puritySource = scala.io.Source.fromFile(purityPath)
      val purity = puritySource.mkString.trim.toDouble
      puritySource.close()
      
      val clippSnv = spark.read.option("header", "true").option("delimiter", "\t").csv(snvPath)
      val clippCna = spark.read.option("header", "true").option("delimiter", "\t").csv(cnaPath)
      val clippMutations = spark.read.option("header", "true").option("delimiter", "\t").csv(maPath)
      val clippStructure = spark.read.option("header", "true").option("delimiter", "\t").csv(ssPath)
      
      val snvWithId = clippSnv
        .withColumn("mutation_id", concat($"chromosome_index", lit("_"), $"position"))
      
      val mutationsWithId = clippMutations
        .withColumn("mutation_id", concat($"chromosome_index", lit("_"), $"position"))
        .select($"mutation_id", $"cluster_index")
      
      val merged1 = snvWithId.join(mutationsWithId, Seq("mutation_id"), "right")
      
      val merged2 = merged1.join(
        clippStructure.select($"cluster_index", $"cellular_prevalence".cast("double")),
        Seq("cluster_index"),
        "left"
      )
      val cnaSegments = clippCna
        .select(
          $"chromosome_index".cast("int"),
          $"start_position".cast("long"),
          $"end_position".cast("long"),
          $"major_cn".cast("int"),
          $"minor_cn".cast("int")
        )
        .collect()
      
      val cnaMap = cnaSegments
        .map(r => (
          r.getAs[Int]("chromosome_index"), 
          r.getAs[Long]("start_position"), 
          r.getAs[Long]("end_position"), 
          r.getAs[Int]("major_cn"), 
          r.getAs[Int]("minor_cn")
        ))
        .groupBy(_._1)
        .mapValues(_.toSeq)
        .view.force.toMap

      val cnaMapBroadcast = spark.sparkContext.broadcast(cnaMap)
      
      val findCnaSegment = udf((chrom: Int, pos: Long) => {
        val segments = cnaMapBroadcast.value.getOrElse(chrom, Seq.empty)
        
        val overlapping = segments.find { seg =>
          seg._2 <= pos && pos <= seg._3
        }
        
        overlapping match {
          case Some(seg) => (2, seg._4, seg._5)
          case None => (2, 1, 1)
        }
      })
      
      // ... rest of the code ...
      
      val withCna = merged2
        .withColumn("cna_info", findCnaSegment($"chromosome_index".cast("int"), $"position".cast("long")))
        .withColumn("normal_cn", $"cna_info._1")
        .withColumn("major_cn", $"cna_info._2")
        .withColumn("minor_cn", $"cna_info._3")
        .drop("cna_info")
      
      withCna
        .withColumn("tumour_content", lit(purity))
        .withColumn("cluster_id", $"cluster_index".cast("int"))
        .select(
          $"mutation_id",
          $"ref_counts".cast("int"),
          $"alt_counts".cast("int"),
          $"normal_cn",
          $"major_cn",
          $"minor_cn",
          $"cellular_prevalence",
          $"tumour_content",
          $"cluster_id"
        )
    }
    

    println("\n=== Processing CLiPP Data ===")
    
    // Step 1: Load and merge CLiPP files
    val clippMerged = createMergeDfClipp()
    
    // Step 2: Compute VAF
    val clippVaf = computePosthocVaf(clippMerged)
    
    // Step 3: Annotate with gene information
    // val annotatedClipp = annotateAndFindDrivers(clippVaf)
    val annotatedClippWithTool = clippVaf.withColumn("Tool", lit("CLiPP"))
    
    val tempOutputPathAnnotated = s"$outputDir/annotated_vaf_results_clipp_TEMP" // Use TEMP name
    val finalOutputAnnotated = s"$outputDir/annotated_vaf_results_clipp.csv"

    annotatedClippWithTool
      .coalesce(1)
      .write
      .mode("overwrite")
      .option("header", "true")
      .csv(tempOutputPathAnnotated)
    
    cleanupSparkOutput(tempOutputPathAnnotated, finalOutputAnnotated)
    
    println(s"CLiPP results saved to: $finalOutputAnnotated")
    println("\n=== CLiPP Post-processing Complete ===")
  }
  def main(args: Array[String]): Unit = {
    val clippDir = args(0)
    val spark = SparkSession.builder()
      .appName("pyclone Postprocessor")
      .master("local[*]")
      .getOrCreate()
    try {
      postprocess(spark, clippDir)
    } catch {
      case e: Exception =>
        System.err.println(s"An error occurred: ${e.getMessage}")
        e.printStackTrace()
    } finally {
      spark.stop()
    }
  }
}
