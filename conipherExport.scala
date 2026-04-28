package pipeline.tools

import org.apache.spark.sql.SparkSession

import java.io.{BufferedReader, File, InputStreamReader, PrintWriter}
import java.nio.file.Files
import java.util.Locale
import java.util.zip.GZIPInputStream

import pipeline.config.ConipherExportConfig
import pipeline.traits.UnifiedTool

/** One VCF (single-sample **or** multisample) + segment TSV(s) → `CONIPHER.tsv`
  * and `CONIPHER_SEG.tsv`.
  *
  * **Samples:** every genotype column is exported **except** a column whose
  * name is exactly `NORMAL` (case-insensitive). `SAMPLE` in `CONIPHER.tsv` is
  * the VCF column name with `-` → `.`.
  *
  * **Rows:** SNV (single-base REF/ALT), **no** `FILTER` check; AD = first two
  * values in `AD`. One row per (site × sample) with usable AD. `CASE_ID` from
  * `--patient-id`. Copy numbers: segment `sample` matches output `SAMPLE` (same
  * normalization), else all segments. `ACF` = segment `purity`; `PLOIDY` =
  * segment `total` (same overlapping row as copy numbers). Missing column →
  * warning + fallback (ACF 0.3, PLOIDY 2); no overlap or empty cell → `NA`.
  *
  * **Clustering:** `--cluster-file` (PyClone-VI `*.clusters.tsv`) also writes
  * `CONIPHER_CLUSTERS.tsv` with `CLUSTER`, `CCF_PHYLO` (`cp`), `CCF_OBS`
  * (`expected_vaf` if present, else alt/(ref+alt)), `MUT_COPY` (`cp * (major_cn
  * + minor_cn)`), and mutation-level `major_cn`/`minor_cn` for
  * `COPY_NUMBER_A`/`COPY_NUMBER_B` when matched (`mutation_id` + `sample_id`
  * after `-`→`.`). `CONIPHER.tsv` stays the standard columns only. **VCF is
  * required** for mutation rows and `REF`/`ALT`; the cluster TSV does not
  * replace it.
  */
object ConipherExportTool extends UnifiedTool[ConipherExportConfig] {

  private val AcfFallback = 0.3
  private val PloidyFallback = 2.0

  private case class SegmentColFlags(hasTotal: Boolean, hasPurity: Boolean)

  private case class SegmentRow(
      sampleRaw: String,
      chromRaw: String,
      start: Long,
      end: Long,
      major: Double,
      minor: Double,
      /** Segment TSV `purity` → CONIPHER `ACF`. */
      purity: Option[Double],
      /** Segment TSV `total` → CONIPHER `PLOIDY`. */
      total: Option[Double]
  ) {
    def chromNorm: String = stripChr(chromRaw)
  }

  private case class VariantRow(
      sampleOut: String,
      chrDisplay: String,
      chromNorm: String,
      pos: Long,
      ref: String,
      alt: String,
      refCount: Int,
      varCount: Int,
      depth: Int
  )

  /** Key: normalized sample + chrom + pos (matches PyClone `mutation_id`
    * chr_POS or chr:pos:ref).
    */
  private case class ClusterMutKey(
      sampleKey: String,
      chromNorm: String,
      pos: Long
  )

  private case class ClusterMutRow(
      clusterId: Int,
      cp: Double,
      ccfObs: Double,
      mutCopy: Double,
      majorCn: Double,
      minorCn: Double
  )

  override def preprocess(
      spark: SparkSession,
      config: ConipherExportConfig
  ): Unit = {
    val vcfPath = config.vcfPath.trim
    val segPaths = expandSegmentPaths(config.segmentPaths)

    if (vcfPath.isEmpty)
      throw new IllegalArgumentException(
        "preprocess requires --vcf (needed for REF/ALT and AD)"
      )
    if (segPaths.isEmpty)
      throw new IllegalArgumentException(
        "preprocess requires at least one --segments path"
      )
    if (!new File(vcfPath).exists())
      throw new RuntimeException(s"VCF not found: $vcfPath")
    config.clusterFilePath.foreach { p =>
      val pt = p.trim
      if (pt.nonEmpty && !new File(pt).exists())
        throw new RuntimeException(s"Cluster TSV not found: $pt")
    }
    segPaths.foreach { p =>
      if (!new File(p).exists())
        throw new RuntimeException(s"Segments file not found: $p")
    }

    val outDir = new File(config.outputDir.trim)
    if (!outDir.isDirectory && !outDir.mkdirs()) {
      throw new RuntimeException(s"Cannot create output directory: $outDir")
    }

    println("\n=== CONIPHER export preprocess ===")
    println(s"[INFO] Segment file(s): ${segPaths.mkString(", ")}")
    println(s"[INFO] Output dir: ${outDir.getAbsolutePath}")
    val patientId = config.patientId.trim
    if (patientId.isEmpty)
      throw new IllegalArgumentException(
        "patient id is empty (set --patient-id or CONIPHER_PATIENT_ID)"
      )
    println(s"[INFO] CONIPHER.tsv CASE_ID (patient): $patientId")

    println(s"[INFO] VCF (one file, mono- or multisample): $vcfPath")
    val vcfNames = peekVcfSampleNames(vcfPath)
    println(
      s"[INFO] VCF genotype column(s): ${vcfNames.length} (${vcfNames.mkString(", ")})"
    )
    val specs = exportSpecsExcludingNormal(vcfNames)
    val skipped =
      vcfNames.indices.filter(i => isVcfNormalColumn(vcfNames(i))).map(vcfNames)
    if (skipped.nonEmpty) {
      println(
        s"[INFO] Skipped VCF column(s) (NORMAL): ${skipped.mkString(", ")}"
      )
    }
    println(
      s"[INFO] CONIPHER.tsv export (${specs.length} sample(s)): " +
        specs.map { case (i, id) => s"$id←${vcfNames(i)}" }.mkString(", ")
    )
    val variants = parseSnvsForSamples(vcfPath, specs)
    if (variants.isEmpty) {
      println(
        "[WARN] No SNVs with usable AD for any exported (non-NORMAL) sample. " +
          s"VCF columns: ${vcfNames.mkString(", ")}."
      )
    } else {
      println(
        s"[INFO] CONIPHER mutation rows (all samples): ${variants.length}"
      )
    }

    val clusterMapOpt =
      if (config.clustered) {
        val p = config.clusterFilePath.getOrElse(
          throw new IllegalArgumentException(
            "clustered export requires --cluster-file or CONIPHER_CLUSTER_FILE"
          )
        )
        if (!new File(p).exists())
          throw new RuntimeException(s"Cluster TSV not found: $p")
        println(
          s"[INFO] Cluster TSV (PyClone-style): $p → will write CONIPHER_CLUSTERS.tsv"
        )
        val m = readClusterMutationsTsv(p)
        println(s"[INFO] Cluster table keys (sample×chr×pos): ${m.size}")
        Some(m)
      } else {
        println("[INFO] No --cluster-file: skip CONIPHER_CLUSTERS.tsv")
        None
      }

    val (segments, segColFlags) = readAllSegmentsWithColumnFlags(segPaths)
    if (segments.isEmpty)
      throw new RuntimeException("No segment rows parsed from segment file(s)")
    if (!segColFlags.hasTotal) {
      println(
        "[WARN] No `total` column in segment TSV(s); CONIPHER PLOIDY falls back to 2 where overlap exists and no value"
      )
    }
    if (!segColFlags.hasPurity) {
      println(
        "[WARN] No `purity` column in segment TSV(s); CONIPHER ACF falls back to 0.3 where overlap exists and no value"
      )
    }

    val segsBySampleKey = segments.groupBy(s => normSampleKey(s.sampleRaw))

    val mutPath = new File(outDir, "CONIPHER.tsv")
    val segOutPath = new File(outDir, "CONIPHER_SEG.tsv")

    writeConipherMutTsv(
      mutPath,
      patientId,
      variants,
      segments,
      segsBySampleKey,
      segColFlags,
      clusterByMut = Map.empty,
      clusteredFormat = false
    )
    val clustersOutPath = new File(outDir, "CONIPHER_CLUSTERS.tsv")
    clusterMapOpt.foreach { m =>
      writeConipherMutTsv(
        clustersOutPath,
        patientId,
        variants,
        segments,
        segsBySampleKey,
        segColFlags,
        clusterByMut = m,
        clusteredFormat = true
      )
    }
    writeConipherSegTsv(segOutPath, segments)

    println(s"[INFO] Wrote: ${mutPath.getAbsolutePath}")
    clusterMapOpt.foreach { _ =>
      println(s"[INFO] Wrote: ${clustersOutPath.getAbsolutePath}")
    }
    println(s"[INFO] Wrote: ${segOutPath.getAbsolutePath}")
    println("=== CONIPHER export preprocess done ===")
  }

  override def main(args: Array[String]): Unit = {
    if (args.isEmpty) {
      System.err.println("Usage: <task> [options]")
      System.err.println("  Tasks: preprocess | process | postprocess")
      System.err.println(
        "  preprocess --vcf <one .vcf[.gz]> --segments ... --patient-id ID [--output <dir>] [--clustered --cluster-file <clusters.tsv>]"
      )
      System.err.println(
        "    Exports all VCF genotype columns except name NORMAL (any case). SAMPLE in TSV = VCF names (- → .)."
      )
      System.err.println(
        "    Optional PyClone-VI *.clusters.tsv: writes CONIPHER_CLUSTERS.tsv (CONIPHER.tsv stays unchanged)."
      )
      System.err.println(
        "  Env if a flag is omitted: CONIPHER_WORKDIR/--output; CONIPHER_VCF/--vcf; CONIPHER_SEGMENTS/--segments;"
      )
      System.err.println(
        "  CONIPHER_PATIENT_ID/--patient-id; CONIPHER_CLUSTER_FILE/--cluster-file."
      )
      sys.exit(1)
    }

    val task = args(0)
    val conf = buildConfig(args.drop(1))
    val spark =
      pipeline.util.SparkSessionFactory.create(s"ConipherExport-$task")
    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "preprocess"  => preprocess(spark, conf)
        case "process"     => process(spark, conf)
        case "postprocess" => postprocess(spark, conf)
        case _             =>
          System.err.println(s"Unknown task: $task")
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"ConipherExport Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def buildConfig(args: Array[String]): ConipherExportConfig = {
    var vcf = ""
    val segBuf = scala.collection.mutable.ArrayBuffer.empty[String]
    var out = ""
    var patientId = ""
    var explicitClustered = false
    var clusterFile = ""

    var i = 0
    while (i < args.length) {
      args(i) match {
        case "--vcf" =>
          require(i + 1 < args.length, "--vcf needs a value")
          vcf = args(i + 1).trim
          i += 2
        case "--segments" =>
          require(i + 1 < args.length, "--segments needs a value")
          args(i + 1).trim
            .split(',')
            .map(_.trim)
            .filter(_.nonEmpty)
            .foreach(segBuf += _)
          i += 2
        case "--output" =>
          require(i + 1 < args.length, "--output needs a value")
          out = args(i + 1).trim
          i += 2
        case "--patient-id" =>
          require(i + 1 < args.length, "--patient-id needs a value")
          patientId = args(i + 1).trim
          i += 2
        case "--clustered" =>
          explicitClustered = true
          i += 1
        case "--cluster-file" =>
          require(i + 1 < args.length, "--cluster-file needs a value")
          clusterFile = args(i + 1).trim
          i += 2
        case other =>
          System.err.println(s"Unknown argument: $other")
          sys.exit(1)
      }
    }

    if (out.isEmpty) {
      out = sys.env
        .get("CONIPHER_WORKDIR")
        .map(_.trim)
        .filter(_.nonEmpty)
        .getOrElse("")
      if (out.isEmpty) {
        System.err.println("ERROR: set --output or CONIPHER_WORKDIR")
        sys.exit(1)
      }
    }
    if (segBuf.isEmpty) {
      val segEnv = sys.env
        .get("CONIPHER_SEGMENTS")
        .map(_.trim)
        .filter(_.nonEmpty)
        .getOrElse("")
      if (segEnv.isEmpty) {
        System.err.println("ERROR: set --segments or CONIPHER_SEGMENTS")
        sys.exit(1)
      }
      segEnv.split(',').map(_.trim).filter(_.nonEmpty).foreach(segBuf += _)
      if (segBuf.isEmpty) {
        System.err.println(
          "ERROR: CONIPHER_SEGMENTS must list at least one path"
        )
        sys.exit(1)
      }
    }

    val baseDir = new File(out).getCanonicalFile

    if (clusterFile.isEmpty) {
      clusterFile = sys.env
        .get("CONIPHER_CLUSTER_FILE")
        .map(_.trim)
        .filter(_.nonEmpty)
        .getOrElse("")
    }
    val clusterResolved =
      if (clusterFile.nonEmpty) Some(resolveAgainstBase(clusterFile, baseDir))
      else None

    if (vcf.isEmpty) {
      vcf =
        sys.env.get("CONIPHER_VCF").map(_.trim).filter(_.nonEmpty).getOrElse("")
      if (vcf.isEmpty) {
        System.err.println(
          "ERROR: set --vcf or CONIPHER_VCF (required for REF/ALT and AD)"
        )
        sys.exit(1)
      }
    }
    vcf = resolveAgainstBase(vcf, baseDir)

    val resolvedSegs = segBuf.map(p => resolveAgainstBase(p, baseDir)).toSeq

    if (resolvedSegs.isEmpty) {
      System.err.println(
        "ERROR: after resolving paths, no segment files (check --segments / CONIPHER_SEGMENTS)"
      )
      sys.exit(1)
    }

    if (patientId.isEmpty) {
      patientId = sys.env
        .get("CONIPHER_PATIENT_ID")
        .map(_.trim)
        .filter(_.nonEmpty)
        .getOrElse("")
      if (patientId.isEmpty) {
        System.err.println("ERROR: set --patient-id or CONIPHER_PATIENT_ID")
        sys.exit(1)
      }
    }

    if (explicitClustered && clusterResolved.isEmpty) {
      System.err.println(
        "ERROR: --clustered requires --cluster-file or CONIPHER_CLUSTER_FILE"
      )
      sys.exit(1)
    }

    ConipherExportConfig(
      vcfPath = vcf,
      segmentPaths = resolvedSegs,
      patientId = patientId,
      clustered = clusterResolved.nonEmpty,
      clusterFilePath = clusterResolved,
      outputDir = out
    )
  }

  /** Genotype column named exactly `NORMAL` (case-insensitive) is skipped. */
  private def isVcfNormalColumn(sampleName: String): Boolean =
    sampleName.trim.equalsIgnoreCase("NORMAL")

  /** Per-column CONIPHER `SAMPLE` = VCF name with `-` → `.`; excludes NORMAL.
    */
  private def exportSpecsExcludingNormal(
      vcfNames: IndexedSeq[String]
  ): Seq[(Int, String)] = {
    val idxs = vcfNames.indices.filter(i => !isVcfNormalColumn(vcfNames(i)))
    if (idxs.isEmpty)
      throw new RuntimeException(
        "No VCF genotype columns left after removing NORMAL (need at least one non-NORMAL sample)"
      )
    idxs.map(i => (i, normSampleKey(vcfNames(i))))
  }

  private def peekVcfSampleNames(vcfPath: String): IndexedSeq[String] = {
    val reader = openReader(vcfPath)
    try {
      var line = reader.readLine()
      while (line != null && !line.startsWith("#CHROM")) {
        line = reader.readLine()
      }
      if (line == null || !line.startsWith("#CHROM")) {
        throw new RuntimeException("VCF has no #CHROM header")
      }
      line.split("\t").drop(9).toIndexedSeq
    } finally reader.close()
  }

  /** Match segment `sample` / CONIPHER `SAMPLE` after hyphen → dot (CONIPHER
    * convention).
    */
  private def normSampleKey(s: String): String =
    s.trim.replace("-", ".")

  private def resolveAgainstBase(path: String, baseDir: File): String = {
    val p = path.trim
    if (p.isEmpty) ""
    else {
      val f = new File(p)
      if (f.isAbsolute) p else new File(baseDir, p).getCanonicalPath
    }
  }

  private def expandSegmentPaths(paths: Seq[String]): Seq[String] =
    paths.flatMap(_.split(',')).map(_.trim).filter(_.nonEmpty)

  private def openReader(path: String): BufferedReader = {
    val fsIn = Files.newInputStream(new File(path).toPath)
    val in =
      if (path.toLowerCase(Locale.ROOT).endsWith(".gz"))
        new GZIPInputStream(fsIn)
      else fsIn
    new BufferedReader(new InputStreamReader(in, "UTF-8"))
  }

  private def stripChr(c: String): String =
    if (c.toLowerCase(Locale.ROOT).startsWith("chr")) c.substring(3) else c

  private def normHeader(s: String): String =
    s.trim.toLowerCase(Locale.ROOT).replaceAll("[^a-z0-9]", "")

  private def readSegmentsTsv(
      path: String
  ): (Vector[SegmentRow], SegmentColFlags) = {
    val reader = openReader(path)
    try {
      val first = reader.readLine()
      if (first == null)
        return (
          Vector.empty,
          SegmentColFlags(hasTotal = false, hasPurity = false)
        )
      val h = first.split("\t").map(_.trim).map(normHeader)
      def idx(cands: String*): Int =
        cands.iterator
          .map(c => normHeader(c))
          .map(cn => h.indexWhere(_ == cn))
          .find(_ >= 0)
          .getOrElse(-1)

      val iChr = idx("chrom", "chr", "chromosome")
      val iSamp = idx("sample", "sampleid")
      val iStart = idx("start", "startpos", "startbp")
      val iEnd = idx("end", "endpos", "stop")
      val iMaj = idx("major", "nmajor", "copy_number_a")
      val iMin = idx("minor", "nminor", "copy_number_b")
      val iTotal = idx("total", "ntotal", "ploidy")
      val iPurity = idx("purity")
      if (
        iChr < 0 || iSamp < 0 || iStart < 0 || iEnd < 0 || iMaj < 0 || iMin < 0
      ) {
        throw new RuntimeException(
          "Segments TSV must contain chrom/chr, sample, start, end, major, minor (or nMajor/nMinor) columns"
        )
      }

      val buf = scala.collection.mutable.ArrayBuffer.empty[SegmentRow]
      var line = reader.readLine()
      while (line != null) {
        if (line.trim.nonEmpty && !line.startsWith("#")) {
          val t = line.split("\t").map(_.trim)
          def get(i: Int): String = if (i < t.length) t(i) else ""

          val chromRaw = get(iChr)
          val sample = get(iSamp)
          val start = scala.util.Try(get(iStart).toLong).getOrElse(-1L)
          val end = scala.util.Try(get(iEnd).toLong).getOrElse(-1L)
          val major = scala.util.Try(get(iMaj).toDouble).getOrElse(Double.NaN)
          val minor = scala.util.Try(get(iMin).toDouble).getOrElse(Double.NaN)
          val purityOpt =
            if (iPurity >= 0) {
              scala.util
                .Try(get(iPurity).toDouble)
                .toOption
                .filter(x => !x.isNaN)
            } else None
          val totalOpt =
            if (iTotal >= 0) {
              scala.util
                .Try(get(iTotal).toDouble)
                .toOption
                .filter(x => !x.isNaN)
            } else None
          if (
            sample.nonEmpty && chromRaw.nonEmpty && start >= 0 && end >= start && !major.isNaN && !minor.isNaN
          ) {
            buf += SegmentRow(
              sample,
              chromRaw,
              start,
              end,
              major,
              minor,
              purityOpt,
              totalOpt
            )
          }
        }
        line = reader.readLine()
      }
      (
        buf.toVector,
        SegmentColFlags(hasTotal = iTotal >= 0, hasPurity = iPurity >= 0)
      )
    } finally reader.close()
  }

  /** Map-only parse (VCF + cluster): includes cluster rows even when ref+alt =
    * 0 so lookups stay aligned with PyClone output.
    */
  private def readClusterMutationsTsv(
      path: String
  ): Map[ClusterMutKey, ClusterMutRow] = {
    val reader = openReader(path)
    try {
      val first = reader.readLine()
      if (first == null) return Map.empty
      val h = first.split("\t").map(_.trim).map(normHeader)
      def idx(cands: String*): Int =
        cands.iterator
          .map(c => normHeader(c))
          .map(cn => h.indexWhere(_ == cn))
          .find(_ >= 0)
          .getOrElse(-1)

      val iMut = idx("mutation_id", "mutationid")
      val iSamp = idx("sample_id", "sampleid", "sample")
      val iCl = idx("cluster_id", "clusterid", "cluster")
      val iCp = idx("cp", "cellularprevalence", "ccf_phylo")
      val iMaj = idx("major_cn", "majorcn", "majcopy", "copy_number_a")
      val iMin = idx("minor_cn", "minorcn", "mincopy", "copy_number_b")
      val iRef = idx("ref_counts", "refcounts")
      val iAlt = idx("alt_counts", "altcounts")
      val iEvaf = idx("expected_vaf", "expectedvaf", "ccf_obs")

      if (iMut < 0 || iSamp < 0 || iCl < 0 || iCp < 0 || iMaj < 0 || iMin < 0) {
        throw new RuntimeException(
          "Cluster TSV must contain mutation_id, sample_id, cluster_id, cp (or cellular_prevalence), major_cn, minor_cn"
        )
      }

      val buf = scala.collection.mutable.ArrayBuffer
        .empty[(ClusterMutKey, ClusterMutRow)]
      var line = reader.readLine()
      while (line != null) {
        if (line.trim.nonEmpty && !line.startsWith("#")) {
          val t = line.split("\t").map(_.trim)
          def get(i: Int): String = if (i < t.length) t(i) else ""

          val mid = get(iMut)
          val sampleRaw = get(iSamp)
          parseMutationLoc(mid).foreach { case (chromNorm, pos) =>
            val sk = normSampleKey(sampleRaw)
            if (sk.nonEmpty) {
              val clusterId = scala.util.Try(get(iCl).toInt).getOrElse(-1)
              val cp = scala.util.Try(get(iCp).toDouble).getOrElse(Double.NaN)
              val maj = scala.util.Try(get(iMaj).toDouble).getOrElse(Double.NaN)
              val min = scala.util.Try(get(iMin).toDouble).getOrElse(Double.NaN)
              val refC =
                if (iRef >= 0) scala.util.Try(get(iRef).toInt).getOrElse(0)
                else 0
              val altC =
                if (iAlt >= 0) scala.util.Try(get(iAlt).toInt).getOrElse(0)
                else 0
              val depth = refC + altC
              val evafOpt =
                if (iEvaf >= 0)
                  scala.util.Try(get(iEvaf).toDouble).toOption.filter(!_.isNaN)
                else None
              val ccfObs =
                evafOpt.getOrElse(
                  if (depth > 0) altC.toDouble / depth.toDouble
                  else Double.NaN
                )
              val mutCopy =
                if (!cp.isNaN && !maj.isNaN && !min.isNaN) cp * (maj + min)
                else Double.NaN
              if (clusterId >= 0 && !cp.isNaN && !maj.isNaN && !min.isNaN) {
                buf += ClusterMutKey(sk, chromNorm, pos) -> ClusterMutRow(
                  clusterId,
                  cp,
                  ccfObs,
                  mutCopy,
                  maj,
                  min
                )
              }
            }
          }
        }
        line = reader.readLine()
      }
      buf.toMap
    } finally reader.close()
  }

  /** `chr10_13061877`, `chr10:13061877`, or `chr10:13061877:G` → (chromNorm,
    * pos).
    */
  private def parseMutationLoc(mutationId: String): Option[(String, Long)] = {
    val raw = mutationId.trim
    if (raw.isEmpty) return None
    if (raw.contains(":")) {
      val p = raw.split(":", -1)
      if (p.length >= 2) {
        val chromNorm = stripChr(p(0))
        val pos = scala.util.Try(p(1).toLong).getOrElse(-1L)
        if (chromNorm.nonEmpty && pos > 0) Some((chromNorm, pos)) else None
      } else None
    } else {
      val u = raw.stripPrefix("chr").stripPrefix("CHR")
      val ix = u.indexOf('_')
      if (ix > 0 && ix < u.length - 1) {
        val chromNorm = stripChr(u.substring(0, ix))
        val pos = scala.util.Try(u.substring(ix + 1).toLong).getOrElse(-1L)
        if (chromNorm.nonEmpty && pos > 0) Some((chromNorm, pos)) else None
      } else None
    }
  }

  /** Merge segment files; flags are true only if **every** file had that
    * column.
    */
  private def readAllSegmentsWithColumnFlags(
      paths: Seq[String]
  ): (Vector[SegmentRow], SegmentColFlags) = {
    var combined = Vector.empty[SegmentRow]
    var allHaveTotal = true
    var allHavePurity = true
    paths.foreach { p =>
      val (vec, flags) = readSegmentsTsv(p)
      combined = combined ++ vec
      allHaveTotal &&= flags.hasTotal
      allHavePurity &&= flags.hasPurity
    }
    (
      combined,
      SegmentColFlags(hasTotal = allHaveTotal, hasPurity = allHavePurity)
    )
  }

  /** Last overlapping segment in file order wins: major, minor, total (ploidy),
    * purity (ACF).
    */
  private def overlapSegmentFields(
      chromNorm: String,
      pos: Long,
      segments: Vector[SegmentRow]
  ): (Option[Double], Option[Double], Option[Double], Option[Double]) = {
    var a: Option[Double] = None
    var b: Option[Double] = None
    var tot: Option[Double] = None
    var pur: Option[Double] = None
    segments.foreach { s =>
      if (s.chromNorm == chromNorm && s.start <= pos && pos <= s.end) {
        a = Some(s.major)
        b = Some(s.minor)
        tot = s.total
        pur = s.purity
      }
    }
    (a, b, tot, pur)
  }

  private def fmtD(x: Double): String =
    if (x.isNaN) "NA"
    else if (x == x.floor) x.toInt.toString
    else
      String
        .format(Locale.US, "%.6f", Double.box(x))
        .replaceAll("0*$", "")
        .replaceAll("\\.$", "")

  private def parseSnvsForSamples(
      vcfPath: String,
      specs: Seq[(Int, String)]
  ): Vector[VariantRow] = {
    val reader = openReader(vcfPath)
    try {
      val buf = scala.collection.mutable.ArrayBuffer.empty[VariantRow]
      var line = reader.readLine()
      while (line != null && !line.startsWith("#CHROM")) {
        line = reader.readLine()
      }
      if (line == null || !line.startsWith("#CHROM")) {
        throw new RuntimeException("VCF has no #CHROM header")
      }
      val headerFields = line.split("\t")
      if (headerFields.length <= 9)
        throw new RuntimeException("VCF has no sample columns")

      line = reader.readLine()
      while (line != null) {
        if (!line.startsWith("#")) {
          specs.foreach { case (sampleIdx, sampleOut) =>
            val col = 9 + sampleIdx
            parseDataLineSampleAd(line, col, sampleOut).foreach(buf += _)
          }
        }
        line = reader.readLine()
      }
      buf.toVector
    } finally reader.close()
  }

  /** AD from genotype column index `sampleCol` (absolute tab index in VCF row).
    */
  private def parseDataLineSampleAd(
      line: String,
      sampleCol: Int,
      sampleOut: String
  ): Option[VariantRow] = {
    val f = line.split("\t")
    if (f.length <= sampleCol) return None

    val chromRaw = f(0)
    val chromNorm = stripChr(chromRaw)
    val pos = f(1).toLong
    val ref = f(3).toUpperCase(Locale.ROOT)
    val altField = f(4).toUpperCase(Locale.ROOT)
    if (ref.length != 1) return None
    val altAllele = altField.split(",", -1).head
    if (altAllele.length != 1 || altAllele == ".") return None

    val formatKeys = f(8).split(":")
    val adIdx = formatKeys.indexOf("AD")
    if (adIdx < 0) return None
    val sampleVals = f(sampleCol).split(":")
    if (adIdx >= sampleVals.length || sampleVals(adIdx) == ".") return None
    val adParts = sampleVals(adIdx).split(",")
    if (adParts.length < 2) return None
    val refCount =
      try adParts(0).toInt
      catch { case _: Exception => return None }
    val varCount =
      try adParts(1).toInt
      catch { case _: Exception => return None }
    if (refCount <= 0 && varCount <= 0) return None

    val depth = refCount + varCount
    Some(
      VariantRow(
        sampleOut,
        chromRaw,
        chromNorm,
        pos,
        ref,
        altAllele,
        refCount,
        varCount,
        depth
      )
    )
  }

  private def contigSortKey(chromNorm: String): (Int, String) = {
    val u = chromNorm.toUpperCase(Locale.ROOT)
    val n =
      if (u.nonEmpty && u.forall(Character.isDigit))
        scala.util.Try(u.toInt).getOrElse(1000)
      else 1000
    (n, u)
  }

  private def writeConipherMutTsv(
      file: File,
      patientId: String,
      rows: Vector[VariantRow],
      allSegments: Vector[SegmentRow],
      segsBySampleKey: Map[String, Vector[SegmentRow]],
      segmentColFlags: SegmentColFlags,
      clusterByMut: Map[ClusterMutKey, ClusterMutRow],
      clusteredFormat: Boolean
  ): Unit = {
    val pw = new PrintWriter(file, "UTF-8")
    try {
      val clustered = clusteredFormat
      if (clustered) {
        pw.println(
          "CASE_ID\tSAMPLE\tCHR\tPOS\tREF\tALT\tREF_COUNT\tVAR_COUNT\tDEPTH\tCLUSTER\tCCF_PHYLO\tCCF_OBS\tMUT_COPY\tCOPY_NUMBER_A\tCOPY_NUMBER_B\tACF\tPLOIDY"
        )
      } else {
        pw.println(
          "CASE_ID\tSAMPLE\tCHR\tPOS\tREF\tALT\tREF_COUNT\tVAR_COUNT\tDEPTH\tCOPY_NUMBER_A\tCOPY_NUMBER_B\tACF\tPLOIDY"
        )
      }
      val sorted = rows.sortBy(v =>
        (v.sampleOut, contigSortKey(v.chromNorm), v.pos, v.ref, v.alt)
      )
      sorted.foreach { r =>
        val pool =
          segsBySampleKey
            .get(normSampleKey(r.sampleOut))
            .filter(_.nonEmpty)
            .getOrElse(allSegments)
        val (a, b, tot, pur) = overlapSegmentFields(r.chromNorm, r.pos, pool)
        val ck = ClusterMutKey(normSampleKey(r.sampleOut), r.chromNorm, r.pos)
        val cl = clusterByMut.get(ck)

        val (ca, cb) =
          if (clusteredFormat) {
            cl match {
              case Some(c) => (fmtD(c.majorCn), fmtD(c.minorCn))
              case None    =>
                (a.map(fmtD).getOrElse("NA"), b.map(fmtD).getOrElse("NA"))
            }
          } else {
            (a.map(fmtD).getOrElse("NA"), b.map(fmtD).getOrElse("NA"))
          }

        val ploidyStr =
          if (a.isEmpty) "NA"
          else if (tot.isDefined) fmtD(tot.get)
          else if (segmentColFlags.hasTotal) "NA"
          else fmtD(PloidyFallback)
        val acfStr =
          if (a.isEmpty) "NA"
          else if (pur.isDefined) fmtD(pur.get)
          else if (segmentColFlags.hasPurity) "NA"
          else fmtD(AcfFallback)

        if (clustered) {
          val clStr = cl.map(_.clusterId.toString).getOrElse("NA")
          val phyStr = cl.map(c => fmtD(c.cp)).getOrElse("NA")
          val obsStr = cl.map(c => fmtD(c.ccfObs)).getOrElse("NA")
          val mutStr = cl.map(c => fmtD(c.mutCopy)).getOrElse("NA")
          pw.println(
            Seq(
              patientId,
              r.sampleOut,
              r.chrDisplay,
              r.pos.toString,
              r.ref,
              r.alt,
              r.refCount.toString,
              r.varCount.toString,
              r.depth.toString,
              clStr,
              phyStr,
              obsStr,
              mutStr,
              ca,
              cb,
              acfStr,
              ploidyStr
            ).mkString("\t")
          )
        } else {
          pw.println(
            Seq(
              patientId,
              r.sampleOut,
              r.chrDisplay,
              r.pos.toString,
              r.ref,
              r.alt,
              r.refCount.toString,
              r.varCount.toString,
              r.depth.toString,
              ca,
              cb,
              acfStr,
              ploidyStr
            ).mkString("\t")
          )
        }
      }
    } finally pw.close()
  }

  private def writeConipherSegTsv(
      file: File,
      segments: Vector[SegmentRow]
  ): Unit = {
    val pw = new PrintWriter(file, "UTF-8")
    try {
      pw.println(
        "SAMPLE\tCHROM\tSTARTPOS\tENDPOS\tCOPY_NUMBER_A\tCOPY_NUMBER_B"
      )
      segments.foreach { s =>
        pw.println(
          Seq(
            s.sampleRaw,
            s.chromRaw,
            s.start.toString,
            s.end.toString,
            fmtD(s.major),
            fmtD(s.minor)
          ).mkString("\t")
        )
      }
    } finally pw.close()
  }
}
