package pipeline.config

import pipeline.traits.ToolConfig

case class FacetsPostprocessConfig(
  inputVcfPath: String = "",
  inputVcfPaths: Seq[String] = Seq(),
  outputDir: String = "",
  outputFilePath: String = "",
  sampleName: String = "FACETS_SAMPLE",
  gtfParquetPath: String = "",
  driverGenes: Seq[String] = Seq(
    "BRAF", "NRAS", "NF1", "PTEN", "CDKN2A", "TP53",
    "KIT", "EGFR", "PDGFRA", "GNAQ", "GNA11", "CTNNB1", "MAP2K1"
  )
) extends ToolConfig
