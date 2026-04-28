package pipeline.config
import pipeline.traits.ToolConfig

// The unifying parent
sealed trait HatchetConfig extends ToolConfig

case class HatchetPreprocessConfig(
    normalBam: String,
    tumorBams: String,
    reference: String,
    outputDir: String,
    refPanel: String,
    isWGS: Boolean,
    sampleName: String,
    snps: String,
    processes: Int = 4
) extends HatchetConfig

case class HatchetPostprocessConfig(
    inputPaths: Seq[String] = Seq(),
    outputDir: String = ".",
    outputFilePath: String = ""
) extends HatchetConfig
