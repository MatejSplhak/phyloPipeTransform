package pipeline.config

import pipeline.traits.ToolConfig

case class ConsensusConfig(
    inputDir: String,
    outputBaseDir: String,
    patientId: String,
    sampleId: String,
    consensusMode: String = "voting", // "intersection" or "voting"
    minVotes: Int = 2,
    callerWeights: Map[String, Double] = Map.empty,
    var intermediateParquetPath: String = "",
    normalSampleName: String = "NORMAL"
) extends ToolConfig {

  // outputDir required by ToolConfig trait - points to the actual output location
  override val outputDir: String =
    s"$outputBaseDir/$patientId/$sampleId"

  // Validation
  require(
    consensusMode == "intersection" || consensusMode == "voting",
    "Consensus mode must be 'intersection' or 'voting'"
  )

  if (consensusMode == "voting") {
    require(minVotes > 0, "Minimum votes must be greater than 0")

    if (callerWeights.nonEmpty) {
      require(
        callerWeights.values.forall(_ > 0),
        "All weights must be positive"
      )
    }
  }

  // Get weight for a caller (defaults to 1.0 if not specified)
  def getWeight(callerName: String): Double = {
    callerWeights.getOrElse(callerName, 1.0)
  }

  // Get the sample name for output VCF (patientId + sampleId)
  def getTumorSampleName: String = s"$patientId$sampleId"

  // Get the intermediate parquet path
  def getActualIntermediatePath: String = s"$outputDir/consensus_intermediate"

  // Get the final output VCF path
  def getOutputVcfPath: String =
    s"$outputDir/${patientId}${sampleId}-consensus.vcf"
}
