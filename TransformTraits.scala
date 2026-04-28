package pipeline.traits

import org.apache.spark.sql.{SparkSession, DataFrame}


trait ToolConfig {
  val outputDir: String
}


trait Preprocess[T <: ToolConfig] {
  def preprocess(spark: SparkSession, config: T): Unit = {
    println("[INFO] No preprocess configured. Skipping preprocess.")
  }
}


trait Postprocess[T <: ToolConfig] {
  def postprocess(spark: SparkSession, config: T): Unit = {
    println("[INFO] No postprocess configured. Skipping postprocess.")
  }
}


trait MainProcess[T <: ToolConfig] {
  def process(spark: SparkSession, config: T): Unit = {
    println("[INFO] No main transform process configured. Skipping main transform process.")
  }
}


trait UnifiedTool[T <: ToolConfig] extends Preprocess[T] with Postprocess[T] with MainProcess[T] {
  def main(args: Array[String]): Unit
}
