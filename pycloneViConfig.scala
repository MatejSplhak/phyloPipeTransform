package pipeline.config

import pipeline.traits.ToolConfig

case class PycloneViConfig(
    outputDir: String,
    pycloneInputFile: Option[String] = None,
    pycloneOutputFile: Option[String] = None,
    snvInputFile: Option[String] = None,
    cnaInputFiles: Seq[String] = Seq(),

    pThresh: Double = 0.5,
    baseCcfSep: Double = 0.15,
    nRef: Option[Double] = None,
    cnaPenaltyFactor: Double = 0.5,
    vafSensitivity: Double = 1.0,
    minClusterSizePercent: Double = 0.002,
    annotationFile: Option[String] = None,
    driverGenes: Seq[String] = Seq(
      "TP53",
      "KRAS",
      "APC",
      "PIK3CA",
      "BRAF",
      "EGFR",
      "PTEN",
      "SMAD4"
    )
) extends ToolConfig
