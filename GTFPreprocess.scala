import org.apache.spark.sql.{SparkSession, DataFrame}
import org.apache.spark.sql.functions._
import org.apache.spark.sql.types._

/**
 * GTFPreprocessor
 * * Converts raw GTF files into an optimized Parquet format for genomic annotation.
 * Optimized for speed using a single-pass attribute parser and chromosome partitioning.
 */
object GTFPreprocessor {

  // Case class to define the structure of our parsed attributes
  case class GtfAttributes(
    gene_name: Option[String], 
    gene_id: Option[String], 
    gene_type: Option[String]
  )

  def preprocessGTF(spark: SparkSession, gtfPath: String, outputPath: String): Unit = {
    import spark.implicits._

    println(s"Loading GTF annotation from: $gtfPath")

    // 1. Read raw GTF (Tab-delimited, ignoring lines starting with #)
    val gtfRaw = spark.read
      .option("delimiter", "\t")
      .option("comment", "#")
      .csv(gtfPath)
      .toDF("chromosome", "source", "feature", "start", "end", "score", "strand", "frame", "attributes")

    // 2. Optimized Single-Pass UDF for Attribute Parsing
    // This avoids running three separate regex searches per row.
    val parseAllAttrs = udf((attrs: String) => {
      if (attrs == null) GtfAttributes(None, None, None)
      else {
        val namePattern = """gene_name "([^"]+)"""".r
        val idPattern   = """gene_id "([^"]+)"""".r
        // Matches both 'gene_type' and 'gene_biotype'
        val typePattern = """gene_(?:type|biotype) "([^"]+)"""".r

        GtfAttributes(
          namePattern.findFirstMatchIn(attrs).map(_.group(1)),
          idPattern.findFirstMatchIn(attrs).map(_.group(1)),
          typePattern.findFirstMatchIn(attrs).map(_.group(1))
        )
      }
    })

    // 3. Transformation Pipeline
    val processedDF = gtfRaw
      // Filter for features needed by the Tiered Annotator
      .filter($"feature".isin("gene", "exon", "CDS"))
      // Parse the complex attributes string into a struct
      .withColumn("attr_struct", parseAllAttrs($"attributes"))
      // Flatten the struct and select relevant columns
      .select(
        $"chromosome",
        $"feature",
        $"start".cast("long"),
        $"end".cast("long"),
        $"attr_struct.gene_name".as("gene_name"),
        $"attr_struct.gene_id".as("gene_id"),
        $"attr_struct.gene_type".as("gene_type"),
        $"strand"
      )
      // Drop rows that don't have a gene name (usually non-essential entries)
      .filter($"gene_name".isNotNull)

    println(s"Schema verification:")
    processedDF.printSchema()

    // 4. Save to Parquet
    // We repartition by chromosome to ensure each folder has exactly one file
    // and partition on disk for fast lookup in the join stage.
    println("Writing to Parquet...")
    processedDF
      .repartition($"chromosome") 
      .write
      .mode("overwrite")
      .partitionBy("chromosome")
      .parquet(outputPath)

    println(s"GTF preprocessed and saved successfully to: $outputPath")
  }

  def main(args: Array[String]): Unit = {
    // Basic local Spark configuration
    val spark = SparkSession.builder()
      .appName("GTF Preprocessor")
      .master("local[*]")
      .config("spark.driver.memory", "4g")
      .getOrCreate()

    // Paths - Adjust these based on your environment
    val gtfPath = "gencode.v49.annotation.gtf"
    val outputPath = "preprocessed_gtf.parquet"

    try {
      preprocessGTF(spark, gtfPath, outputPath)
    } catch {
      case e: Exception => 
        println(s"An error occurred during preprocessing: ${e.getMessage}")
        e.printStackTrace()
    } finally {
      spark.stop()
    }
  }
}