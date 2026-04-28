package pipeline.config

import pipeline.traits.ToolConfig

case class CanopyConfig(
    outputDir: String,
    snvFile: Option[String] = None,
    clusterFile: Option[String] = None,
    cnaFiles: Seq[String] = Seq(),
    cnaInclude: Boolean = false,
    clustered: Boolean = false,
    projectName: String = "canopy_project",
    kMin: Int = 3,
    kMax: Int = 5,
    numChain: Int = 15,
    cellLine: Boolean = false,
    epsilonDefault: Double = 0.01
) extends ToolConfig
