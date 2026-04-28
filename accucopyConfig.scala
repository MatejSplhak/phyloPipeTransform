package pipeline.config

import pipeline.traits.ToolConfig

case class AccucopyPostprocessConfig(
  cnvInputPath: String,
  inferInputPath: String,
  outputDir: String,
  sampleName: String = "ACCUCOPY_SAMPLE",
  gtfParquetPath: String = "",
  driverGenes: Seq[String] = Seq(
    "BRAF", "NRAS", "NF1", "PTEN", "CDKN2A", "TP53",
    "KIT", "EGFR", "PDGFRA", "GNAQ", "GNA11", "CTNNB1", "MAP2K1"
  )
) extends ToolConfig
