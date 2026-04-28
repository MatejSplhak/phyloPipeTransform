package pipeline.config

import pipeline.traits.ToolConfig

case class AnnotateCNAConfig(
    inputCNAPath: String,
    outputFile: String,
    gtfParquetPath: String,
    driverGenes: Seq[String] = Seq(
      "BRAF",
      "NRAS",
      "NF1",
      "PTEN",
      "CDKN2A",
      "TP53",
      "KIT",
      "EGFR",
      "PDGFRA",
      "GNAQ",
      "GNA11",
      "CTNNB1",
      "MAP2K1"
    )
) extends ToolConfig {
  override val outputDir: String = {
    val parent = new java.io.File(outputFile).getParent
    if (parent == null) "." else parent
  }
}
