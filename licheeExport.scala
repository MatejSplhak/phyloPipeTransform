package pipeline.tools

import org.apache.spark.sql.SparkSession

import java.io.{BufferedReader, File, InputStreamReader, PrintWriter}
import java.nio.file.Files
import java.util.Locale
import java.util.zip.GZIPInputStream

import pipeline.config.LicheeExportConfig
import pipeline.traits.UnifiedTool

/** Multisample VCF → LICHeE tabular inputs (preprocess).
  *
  * Columns follow VCF sample order; if a sample is named `Normal` (case-insensitive), it is
  * listed first. No synthetic Normal column is added.
  *
  * `profile` uses **0** when the variant is absent in that sample: non-reference GT **and**
  * positive alternate read depth from **AD** when AD is present (otherwise GT alone).
  *
  * Writes under `--output`:
  *   - `lichee_ssnv_sampleProfile.tsv` — SSNV with `profile` before VAF columns (only table file)
  *   - `lichee_clusters.tsv` — only if `--clusters` is passed; centroids match the same column order
  *
  * Optional cluster TSV: either (`chrom`/`CHROM` + `pos`/`position`) or PyClone-style
  * `mutation_id` (`chr:pos:ref`), plus `cluster`/`cluster_id`/`clus`/`group`.
  * Line indices refer to `lichee_ssnv_sampleProfile.tsv` data rows (1-based, excluding header).
  *
  * Rows on **MT/M**, **GL**-prefixed alt contigs, or anything other than autosomes **1–22** and **X/Y**
  * (after optional `chr` prefix) are dropped so LICHeE does not reject the file.
  */
object LicheeExportTool extends UnifiedTool[LicheeExportConfig] {

  private case class MutationLine(
      chrom: String,
      pos: Long,
      description: String,
      vafs: IndexedSeq[Double],
      profile: String
  ) {
    def keyCp: (String, Long) = (chrom, pos)
  }

  override def preprocess(spark: SparkSession, config: LicheeExportConfig): Unit = {
    val vcfPath = config.vcfPath.trim
    if (vcfPath.isEmpty) {
      throw new IllegalArgumentException("preprocess requires --vcf")
    }
    if (!new File(vcfPath).exists()) {
      throw new RuntimeException(s"VCF not found: $vcfPath")
    }
    val outDir = new File(config.outputDir.trim)
    if (!outDir.isDirectory && !outDir.mkdirs()) {
      throw new RuntimeException(s"Cannot create output directory: $outDir")
    }

    println("\n=== LICHeE export preprocess ===")
    println(s"[INFO] VCF: $vcfPath")
    println(s"[INFO] Output dir: ${outDir.getAbsolutePath}")

    val (sampleNames, rawRows, skippedNonNuclear) = parseVcfRecords(vcfPath)
    if (sampleNames.isEmpty) {
      throw new RuntimeException("No samples found in VCF #CHROM header")
    }
    if (skippedNonNuclear > 0) {
      println(
        s"[INFO] Skipped $skippedNonNuclear VCF data line(s) on contigs not allowed for LICHeE (only chr1–22, X, Y; excluded MT/M, GL*, etc.)."
      )
    }

    val sorted = rawRows.sortBy(r => (contigSortKey(r.chrom), r.pos, r.description))
    val withLines = sorted.zipWithIndex.map { case (r, i) => (r, i + 1) }

    val licheeOrder = licheeSampleOrder(sampleNames)
    licheeNormalIndex(sampleNames) match {
      case Some(ni) =>
        println(s"[INFO] Sample '${sampleNames(ni)}' (Normal) listed first; rest in VCF order.")
      case None =>
        println("[INFO] Output column order matches VCF #CHROM (no sample named Normal).")
    }

    val profilePath = new File(outDir, "lichee_ssnv_sampleProfile.tsv")

    writeSsnvFile(profilePath, sampleNames, withLines.map(_._1), includeProfile = true)

    config.clustersTsvPath match {
      case Some(clusterFile) if clusterFile.trim.nonEmpty =>
        val f = new File(clusterFile.trim)
        if (!f.exists()) {
          throw new RuntimeException(s"Cluster TSV not found: $clusterFile")
        }
        println(s"[INFO] Cluster TSV: $clusterFile")
        val clusterPath = new File(outDir, "lichee_clusters.tsv")
        val assignments = readClusterAssignments(f)
        writeClusterFile(clusterPath, sampleNames, withLines, assignments)
        println(s"[INFO] Wrote: ${clusterPath.getAbsolutePath}")
      case _ =>
        println("[INFO] No --clusters: skipping lichee_clusters.tsv")
    }

    println(s"[INFO] Wrote: ${profilePath.getAbsolutePath}")
    println("=== LICHeE export preprocess done ===")
  }

  override def main(args: Array[String]): Unit = {
    if (args.isEmpty) {
      System.err.println("Usage: <task> [options]")
      System.err.println("  Tasks: preprocess | process | postprocess")
      System.err.println(
        "  preprocess --vcf <multisample.vcf[.gz]> --output <dir> [--clusters <assignments.tsv>]"
      )
      sys.exit(1)
    }

    val task = args(0)
    val conf = buildConfig(args.drop(1))
    val spark = pipeline.util.SparkSessionFactory.create(s"LicheeExport-$task")
    spark.sparkContext.setLogLevel("WARN")

    try {
      task match {
        case "preprocess"  => preprocess(spark, conf)
        case "process"     => process(spark, conf)
        case "postprocess" => postprocess(spark, conf)
        case _ =>
          System.err.println(s"Unknown task: $task")
          sys.exit(1)
      }
    } catch {
      case e: Exception =>
        System.err.println(s"LicheeExport Error: ${e.getMessage}")
        e.printStackTrace()
        sys.exit(1)
    } finally {
      spark.stop()
    }
  }

  private def buildConfig(args: Array[String]): LicheeExportConfig = {
    var vcf = ""
    var out = ""
    var clusters: Option[String] = None

    var i = 0
    while (i < args.length) {
      args(i) match {
        case "--vcf" =>
          require(i + 1 < args.length, "--vcf needs a value")
          vcf = args(i + 1).trim
          i += 2
        case "--output" =>
          require(i + 1 < args.length, "--output needs a value")
          out = args(i + 1).trim
          i += 2
        case "--clusters" =>
          require(i + 1 < args.length, "--clusters needs a value")
          clusters = Some(args(i + 1).trim)
          i += 2
        case other =>
          System.err.println(s"Unknown argument: $other")
          sys.exit(1)
      }
    }

    if (out.isEmpty) {
      System.err.println("ERROR: --output is required")
      sys.exit(1)
    }

    LicheeExportConfig(
      vcfPath = vcf,
      clustersTsvPath = clusters,
      outputDir = out
    )
  }

  private def openReader(path: String): BufferedReader = {
    val fsIn = Files.newInputStream(new File(path).toPath)
    val in =
      if (path.toLowerCase(Locale.ROOT).endsWith(".gz")) new GZIPInputStream(fsIn)
      else fsIn
    new BufferedReader(new InputStreamReader(in, "UTF-8"))
  }

  private def parseVcfRecords(
      vcfPath: String
  ): (IndexedSeq[String], Vector[MutationLine], Int) = {
    val reader = openReader(vcfPath)
    try {
      var sampleNames = IndexedSeq.empty[String]
      val buf = scala.collection.mutable.ArrayBuffer.empty[MutationLine]
      var skippedNonNuclear = 0
      var line = reader.readLine()
      while (line != null) {
        if (line.startsWith("#CHROM")) {
          val f = line.split("\t")
          if (f.length > 9) sampleNames = f.drop(9).toIndexedSeq
        } else if (!line.startsWith("#")) {
          val fields = line.split("\t")
          if (
            fields.nonEmpty && !isLicheeAllowedChrom(
              stripChr(fields(0))
            )
          ) {
            skippedNonNuclear += 1
          } else {
            parseVariantLine(line, sampleNames).foreach(buf += _)
          }
        }
        line = reader.readLine()
      }
      (sampleNames, buf.toVector, skippedNonNuclear)
    } finally reader.close()
  }

  /** SSNV only: single-base REF and first ALT (skip non-SNPs / structural). */
  private def parseVariantLine(
      line: String,
      sampleNames: IndexedSeq[String]
  ): Option[MutationLine] = {
    val f = line.split("\t")
    if (f.length < 10 || sampleNames.isEmpty) return None
    val chromRaw = f(0)
    val pos = f(1).toLong
    val ref = f(3).toUpperCase(Locale.ROOT)
    val altField = f(4).toUpperCase(Locale.ROOT)
    if (ref.length != 1) return None
    val altAllele = altField.split(",", -1).head
    if (altAllele.length != 1 || altAllele == ".") return None

    val info = f(7)
    val formatKeys = f(8).split(":")
    val gtIdx = formatKeys.indexOf("GT")
    val adIdx = formatKeys.indexOf("AD")
    if (gtIdx < 0) return None

    val descGene = geneFromInfo(info)
    val desc =
      if (descGene == "." || descGene.isEmpty)
        s"$ref/$altAllele"
      else
        s"$ref/$altAllele $descGene"

    val chrom = stripChr(chromRaw)
    if (!isLicheeAllowedChrom(chrom)) return None

    val vafs = scala.collection.mutable.ArrayBuffer.empty[Double]
    val bits = scala.collection.mutable.ArrayBuffer.empty[Char]
    var s = 0
    while (s < sampleNames.length) {
      val col = 9 + s
      if (col >= f.length) {
        vafs += 0.0
        bits += '0'
      } else {
        val sampleVals = f(col).split(":")
        val gt =
          if (gtIdx < sampleVals.length) sampleVals(gtIdx) else "."

        val (vaf, profilePresent) =
          if (adIdx >= 0 && adIdx < sampleVals.length && sampleVals(adIdx) != ".") {
            val adParts = sampleVals(adIdx).split(",")
            if (adParts.length >= 2) {
              val depths = adParts.map(p => scala.util.Try(p.toInt).getOrElse(0))
              val sum = depths.sum
              val altDepth =
                if (adParts.length == 2) depths(1)
                else depths.drop(1).sum
              val v =
                if (sum <= 0) 0.0
                else altDepth.toDouble / sum
              val present = gtVariantPresent(gt) && altDepth > 0
              (v, present)
            } else (0.0, gtVariantPresent(gt))
          } else {
            (0.0, gtVariantPresent(gt))
          }
        bits += (if (profilePresent) '1' else '0')
        vafs += vaf
      }
      s += 1
    }
    Some(MutationLine(chrom, pos, desc, vafs.toIndexedSeq, bits.mkString))
  }

  private def gtVariantPresent(gt: String): Boolean = {
    if (gt == null || gt.isEmpty || gt == "." || gt == "./.") return false
    val sep = if (gt.contains('|')) '|' else '/'
    gt.split(sep).exists { a =>
      val allele = a.trim
      allele != "." && allele != "0"
    }
  }

  private def geneFromInfo(info: String): String = {
    val sym =
      """(?i)(?:^|;)SYMBOL=([^;|]+)""".r.findFirstMatchIn(info).map(_.group(1).trim)
    sym.getOrElse {
      val annIdx = info.indexOf("ANN=")
      if (annIdx >= 0) {
        val rest = info.substring(annIdx + 4)
        val token = rest.split(",").headOption.getOrElse(rest).split("\\|")
        if (token.length > 3) token(3).trim else "."
      } else "."
    }
  }

  private def stripChr(c: String): String =
    if (c.toLowerCase(Locale.ROOT).startsWith("chr")) c.substring(3) else c

  /** Autosomes 1–22 and X/Y only (after `chr` strip). Excludes MT/M, GL*, and other contigs. */
  private def isLicheeAllowedChrom(chromNoChrPrefix: String): Boolean = {
    val u = chromNoChrPrefix.trim.toUpperCase(Locale.ROOT)
    if (u.isEmpty) return false
    if (u == "M" || u == "MT") return false
    if (u.startsWith("GL")) return false
    if (u == "X" || u == "Y") return true
    if (u.forall(Character.isDigit)) {
      val n = scala.util.Try(u.toInt).getOrElse(-1)
      return n >= 1 && n <= 22
    }
    false
  }

  private def contigSortKey(chrom: String): (Int, String) = {
    val u = chrom.toUpperCase(Locale.ROOT)
    val n = u match {
      case "X"  => 23
      case "Y"  => 24
      case d if d.nonEmpty && d.forall(Character.isDigit) =>
        scala.util.Try(d.toInt).getOrElse(1000)
      case _ => 1000
    }
    (n, u)
  }

  private def fmtVaf(v: Double): String =
    String.format(Locale.US, "%.6f", Double.box(v)).replaceAll("0*$", "").replaceAll("\\.$", ".0")

  private def licheeNormalIndex(vcfSamples: IndexedSeq[String]): Option[Int] = {
    val i = vcfSamples.indexWhere(_.equalsIgnoreCase("normal"))
    if (i >= 0) Some(i) else None
  }

  /** Permutation of VCF sample column indices: Normal first when present, else 0..n-1. */
  private def licheeSampleOrder(vcfSamples: IndexedSeq[String]): IndexedSeq[Int] =
    licheeNormalIndex(vcfSamples) match {
      case Some(nIdx) => nIdx +: vcfSamples.indices.filter(_ != nIdx).toIndexedSeq
      case None       => vcfSamples.indices.toIndexedSeq
    }

  private def licheeHeaderLabels(
      vcfSamples: IndexedSeq[String],
      order: IndexedSeq[Int]
  ): IndexedSeq[String] =
    order.map(i => vcfSamples(i))

  private def licheeVafsRow(r: MutationLine, order: IndexedSeq[Int]): IndexedSeq[Double] =
    order.map(i => r.vafs(i))

  private def licheeProfileRow(r: MutationLine, order: IndexedSeq[Int]): String =
    order
      .map { i =>
        if (i < r.profile.length) r.profile.charAt(i) else '0'
      }
      .mkString

  private def writeSsnvFile(
      out: File,
      vcfSamples: IndexedSeq[String],
      rows: Vector[MutationLine],
      includeProfile: Boolean
  ): Unit = {
    val order = licheeSampleOrder(vcfSamples)
    val headerSamples = licheeHeaderLabels(vcfSamples, order)
    val pw = new PrintWriter(out, "UTF-8")
    try {
      val headParts = scala.collection.mutable.ArrayBuffer[String]()
      headParts += "#chr"
      headParts += "position"
      headParts += "description"
      if (includeProfile) headParts += "profile"
      headParts ++= headerSamples
      pw.println(headParts.mkString("\t"))

      rows.foreach { r =>
        val cells = scala.collection.mutable.ArrayBuffer[String]()
        cells += r.chrom
        cells += r.pos.toString
        cells += r.description
        if (includeProfile) cells += licheeProfileRow(r, order)
        licheeVafsRow(r, order).foreach(v => cells += fmtVaf(v))
        pw.println(cells.mkString("\t"))
      }
    } finally pw.close()
  }

  /** `mutation_id` like `chr16:30996680:C` or `16:30996680:C` → (chrom without chr, pos). */
  private def parseMutationIdToLocus(raw: String): Option[(String, Long)] = {
    val s = raw.trim
    val parts = s.split(":", 3)
    if (parts.length < 2) None
    else {
      val ch = stripChr(parts(0))
      scala.util.Try(parts(1).trim.toLong).toOption.filter(_ > 0).map((ch, _))
    }
  }

  private def readClusterAssignments(file: File): Map[(String, Long), String] = {
    val reader = Files.newBufferedReader(file.toPath)
    try {
      val headerLine = reader.readLine()
      if (headerLine == null) return Map.empty
      val header = headerLine.split("\t").map(_.trim.toLowerCase(Locale.ROOT))
      def idx(names: Set[String]): Int =
        header.zipWithIndex.find { case (h, _) => names.contains(h) }.map(_._2).getOrElse(-1)

      val iChr = idx(Set("chrom", "chr", "#chr", "chrm"))
      val iPos = idx(Set("pos", "position"))
      val iMut = idx(Set("mutation_id", "mutationid"))
      val iClu = idx(Set("cluster", "cluster_id", "clus", "group"))
      if (iClu < 0) {
        throw new RuntimeException(
          s"Cluster TSV needs cluster/cluster_id (and chrom+pos or mutation_id). Got: ${header.mkString(",")}"
        )
      }
      val useCoord = iChr >= 0 && iPos >= 0
      val useMutId = !useCoord && iMut >= 0
      if (!useCoord && !useMutId) {
        throw new RuntimeException(
          s"Cluster TSV needs chrom+position columns or mutation_id. Got: ${header.mkString(",")}"
        )
      }

      val map = scala.collection.mutable.Map.empty[(String, Long), String]
      var line = reader.readLine()
      while (line != null) {
        if (line.trim.nonEmpty && !line.startsWith("#")) {
          val p = line.split("\t")
          if (p.length > iClu) {
            val cl = p(iClu).trim
            val locusOpt =
              if (useCoord && p.length > math.max(iChr, iPos)) {
                val ch = stripChr(p(iChr).trim)
                val pos = scala.util.Try(p(iPos).trim.toLong).getOrElse(0L)
                if (pos > 0 && ch.nonEmpty) Some((ch, pos)) else None
              } else if (useMutId && p.length > iMut) {
                parseMutationIdToLocus(p(iMut))
              } else None

            locusOpt.foreach { case key =>
              if (cl.nonEmpty) map(key) = cl
            }
          }
        }
        line = reader.readLine()
      }
      map.toMap
    } finally reader.close()
  }

  private def writeClusterFile(
      out: File,
      vcfSamples: IndexedSeq[String],
      indexedRows: Vector[(MutationLine, Int)],
      assign: Map[(String, Long), String]
  ): Unit = {
    val order = licheeSampleOrder(vcfSamples)
    val n = order.length
    val byCluster = scala.collection.mutable.Map.empty[String, scala.collection.mutable.ArrayBuffer[Int]]
    indexedRows.foreach { case (mut, lineNo) =>
      assign.get(mut.keyCp).foreach { cid =>
        byCluster.getOrElseUpdate(cid, scala.collection.mutable.ArrayBuffer.empty) += lineNo
      }
    }

    val pw = new PrintWriter(out, "UTF-8")
    try {
      byCluster.toSeq.sortBy(_._1).foreach { case (_, lineNums) =>
        val members = lineNums.sorted.map(i => indexedRows(i - 1)._1).toVector
        if (members.nonEmpty) {
          val profileChars = Array.fill(n)('0')
          var si = 0
          while (si < n) {
            val any1 = members.exists { m =>
              val p = licheeProfileRow(m, order)
              si < p.length && p(si) == '1'
            }
            if (any1) profileChars(si) = '1'
            si += 1
          }
          val profile = profileChars.mkString
          val centroid = Array.ofDim[Double](n)
          var j = 0
          while (j < n) {
            centroid(j) =
              members.map(m => licheeVafsRow(m, order)(j)).sum / members.length
            j += 1
          }
          val vafStr = centroid.map(fmtVaf).mkString("\t")
          val linesStr = lineNums.sorted.mkString(",")
          pw.println(s"$profile\t$vafStr\t$linesStr")
        }
      }
    } finally pw.close()
  }
}
