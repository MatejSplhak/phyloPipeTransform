package pipeline.config

import pipeline.traits.ToolConfig

case class MultiSampleImputeConfig(
    vcfInputs: String,
    bamInputs: String,
    referenceGenome: String,
    outputDir: String,
    scriptPath: String = "./multisample_merge_with_quantify.sh"
) extends ToolConfig
