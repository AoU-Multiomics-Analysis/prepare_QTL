// Render with Cromwell 87. Verify incoming Files and task-generated file lists separately.
import java.nio.file.{Files, Paths}
import com.typesafe.config.ConfigFactory
import languages.wdl.draft3.WdlDraft3LanguageFactory
import scala.collection.mutable
import scala.concurrent.Future
import scala.sys.process._
import wom.WomFileMapper
import wom.callable.CommandTaskDefinition
import wom.callable.MetaValueElement.{MetaValueElementBoolean, MetaValueElementObject}
import wom.expression.EmptyIoFunctionSet
import wom.types._
import wom.values._

object PhasedVcfWomRender extends App {
  val source = Files.readString(Paths.get(args.headOption.getOrElse("."), "workflows/genotype/phased_vcf_to_plink.wdl"))
  val factory = new WdlDraft3LanguageFactory(ConfigFactory.parseString("enabled = true"))
  val bundle = factory.getWomBundle(source, None, "", List.empty, List(factory))
    .fold(errors => sys.error(errors.toString), identity)
  val tasks = bundle.allCallables.values.collect { case t: CommandTaskDefinition => t }
  val requiredFiles = Map(
    "ValidateInputs" -> Set("manifest", "sample_list"),
    "PrepareRegions" -> Set("stream_vcf", "index_file"),
    "SubsetPhasedVcf" -> Set("sample_list"),
    "GatherRegions" -> Set.empty[String],
    "MakePlink" -> Set("vcf", "sample_list", "qc"),
    "CollectQc" -> Set("sample_list")
  )
  val requiredLists = Map(
    "GatherRegions" -> Set("vcfs", "reports", "selected_lists"),
    "CollectQc" -> Set("reports", "selected_lists")
  )
  assert(tasks.map(_.name).toSet == requiredFiles.keySet, "Unexpected workflow tasks")

  // Simulate a backend that honors optional localization and one that downloads the VCF.
  case class Mode(remote: Boolean = false, indexed: Boolean = false, forceLocal: Boolean = false,
                  stream: Boolean = true, part: Int = 0) {
    override def toString = s"remote=$remote, indexed=$indexed, forceLocal=$forceLocal, stream=$stream, part=$part"
  }
  val modes = Map(
    "ValidateInputs" -> Seq(Mode(remote = true), Mode(stream = false)),
    "PrepareRegions" -> Seq(Mode(remote = true, indexed = true),
                            Mode(remote = true, indexed = true, forceLocal = true), Mode(indexed = true)),
    "SubsetPhasedVcf" -> Seq(Mode(remote = true), Mode(), Mode(stream = false),
                            Mode(remote = true, indexed = true), Mode(remote = true, indexed = true, part = 2),
                            Mode(indexed = true, part = 2))
  )
  for {
    task <- tasks
    mode <- modes.getOrElse(task.name, Seq(Mode()))
  } {
    val optionalFiles = if (task.name == "SubsetPhasedVcf") {
      Set(if (mode.stream) "stream_vcf" else "vcf") ++ Option.when(mode.indexed)("index_file")
    } else Set.empty[String]
    val optionalLocalization = task.inputs.collect {
      case i if i.parameterMeta.exists {
        case MetaValueElementObject(fields) => fields.get("localization_optional").contains(MetaValueElementBoolean(true))
        case _ => false
      } => i.name
    }.toSet
    val expectedOptional = if (Set("PrepareRegions", "SubsetPhasedVcf")(task.name)) Set("stream_vcf") else Set.empty[String]
    assert(optionalLocalization == expectedOptional, s"Check localization_optional in ${task.name}")
    def inputUri(name: String): String =
      if (expectedOptional(name)) "gs://bucket/path/chr22.vcf.bgz" else "gs://bucket/" + name
    val prefix = if (task.name == "ValidateInputs") "RNA.v9" else "RNA.v9.mac22.maf0.01"
    val paths = mutable.Map.empty[String, String]
    val expectedLists = mutable.Map.empty[String, Vector[String]]
    val generatedLists = mutable.Map.empty[String, Vector[String]]
    val extraction = task.name match {
      case "ValidateInputs" => Map("extraction_cpu" -> 3, "extraction_memory_gb" -> 7,
                                   "extraction_extra_disk_gb" -> 29, "extraction_preemptible" -> 1)
      case "SubsetPhasedVcf" => Map("threads" -> 3, "memory_gb" -> 7, "extra_disk_gb" -> 29, "preemptible_attempts" -> 1)
      case _ => Map.empty[String, Int]
    }
    def fixture(name: String, typ: WomType): WomValue = typ match {
      case WomSingleFileType =>
        val uri = inputUri(name)
        paths(uri) = if (mode.remote && !mode.forceLocal && optionalLocalization(name)) uri
                     else "/localized/'quoted' \"double\" $(echo bad) `echo bad`; &/" + name
        WomSingleFile(uri)
      case o: WomOptionalType if o.memberType == WomSingleFileType && task.name == "SubsetPhasedVcf" =>
        WomOptionalValue(o.memberType, Option.when(optionalFiles(name))(fixture(name, o.memberType)))
      case a: WomArrayType if a.memberType == WomSingleFileType =>
        // Preserve numeric region order and the original manifest order, including chr22 before chr3.
        val labels = if (task.name == "GatherRegions") (0 to 11).map(i => s"chr22.part$i").toVector
                     else Vector("chr22", "chr3")
        val members = labels.map(label => fixture(s"$label.$name", a.memberType))
        expectedLists(name) = members.map(m => paths(m.valueString))
        WomArray(a, members)
      case WomIntegerType if name == "chromosome_length" => WomInteger(50818468)
      case WomIntegerType if name == "chunk_size_mb" => WomInteger(10)
      case WomIntegerType if name == "chunk_index" => WomInteger(mode.part)
      case WomIntegerType if name == "chunk_count" => WomInteger(if (mode.indexed) 6 else 1)
      case WomIntegerType => WomInteger(extraction.getOrElse(name, 22))
      case WomFloatType => WomFloat(0.01)
      case WomStringType if name == "output_prefix" => WomString(prefix)
      case WomStringType if name == "billing_project" => WomString(if (mode.remote) "test-project" else "")
      case WomBooleanType if name == "include_thresholds_in_prefix" => WomBoolean(true)
      case WomBooleanType if name == "stream_gcs" => WomBoolean(mode.stream)
      case WomBooleanType if name == "remote" => WomBoolean(mode.remote)
      case other => sys.error(s"Unexpected input $name of type $other")
    }
    val inputs = task.inputs.map(i => i -> fixture(i.name, i.womType)).toMap
    assert(expectedLists.keySet == requiredLists.getOrElse(task.name, Set.empty[String]),
           s"Check Array[File] inputs for ${task.name}")
    val listed = expectedLists.values.flatten.toSet
    val individual = paths.collect { case (uri, path) if !listed(path) => uri }.toSet
    val expectedFiles = requiredFiles(task.name) ++ optionalFiles
    assert(individual == expectedFiles.map(inputUri), s"Check File inputs for ${task.name} $mode")
    def localize(v: WomValue): WomValue = WomFileMapper.mapWomFiles(f =>
      WomSingleFile(paths.getOrElse(f.value, f.value)))(v).get
    // Return a cloud URI for write_lines. Only a typed File survives final path mapping.
    val io = new EmptyIoFunctionSet {
      override def writeFile(path: String, content: String): Future[WomSingleFile] = {
        val uri = "gs://generated/" + path
        paths(uri) = "/localized/task files/" + path
        generatedLists(uri) = content.linesIterator.toVector
        Future.successful(WomSingleFile(uri))
      }
    }
    val command = task.instantiateCommand(inputs, io, localize)
      .toEither.fold(errors => sys.error(errors.toString), _.commandString)
    for ((uri, path) <- paths if uri != path) {
      assert(!command.contains(uri), s"Check localization of $uri in ${task.name}")
    }
    if (task.name == "SubsetPhasedVcf" || task.name == "PrepareRegions") {
      assert(command.contains("--chromosome-length 50818468"), "Check the GRCh38 length for chr22")
    }
    if (task.name == "ValidateInputs") {
      assert(command.contains("--extraction-cpu 3 --extraction-memory-gb 7"), "Check extraction CPU and RAM inputs")
      assert(command.contains("--extraction-extra-disk-gb 29 --extraction-preemptible 1"), "Check disk and preemptible inputs")
      assert(command.contains(s"if ${mode.stream}; then"), "Check index lookup switch")
      assert(command.contains("test-project") == mode.remote, "Check billing project for index discovery")
    }
    if (task.name == "SubsetPhasedVcf") {
      assert(command.contains("test-project") == mode.remote, "Check billing project for the GCS reader")
      assert(command.contains("index=''") == !mode.indexed, "Check optional index rendering")
      val region = s"--chunk-index ${mode.part} --chunk-count ${if (mode.indexed) 6 else 1}"
      assert(command.contains(region + " --chunk-size-mb 10"), "Check interval parameters")
      assert(command.contains("--threads 3"), "Check extraction threads")
      assert(command.contains("requested_cpu=3 memory_gib=7 extra_disk_gb=29 preemptible_attempts=1"), "Check resource log")
      val byName = inputs.map { case (input, value) => input.name -> value }
      def runtime(key: String) = task.runtimeAttributes.attributes(key).evaluateValue(byName, io)
        .fold(errors => sys.error(errors.toString), identity)
      assert(runtime("cpu") == WomInteger(3))
      assert(runtime("memory") == WomString("7 GiB"))
      assert(runtime("preemptible") == WomInteger(1))

      // Batch plans output uploads with task inputs alone. A sibling output named stem
      // previously resolved to an empty string here, leaving paths such as ".qc.tsv".
      val planned = task.outputs.filter(_.womType == WomSingleFileType).map { output =>
        val files = output.expression.evaluateFiles(byName, io, output.womType)
          .fold(errors => sys.error(errors.toString), identity)
        output.name -> files.map(_.file.valueString)
      }.toMap
      val stem = if (mode.indexed) s"chr22.part${mode.part}" else "chr22"
      val expected = Map("subset_vcf" -> Set(s"$stem.subset.vcf.gz"),
                         "selected_samples" -> Set(s"$stem.selected.txt"),
                         "qc" -> Set(s"$stem.qc.tsv"))
      assert(planned == expected, s"Unexpected SubsetPhasedVcf upload paths for $mode: $planned")
    } else if (task.name == "PrepareRegions") {
      assert(command.contains(s"if ${mode.remote}; then"), "Check preflight remote flag")
    } else if (task.inputs.exists(_.name == "output_prefix")) {
      assert(command.contains(prefix), s"Missing output prefix in ${task.name}")
    }
    assert(generatedLists.size == expectedLists.size, s"Check task-local file lists in ${task.name}")
    for ((name, expected) <- expectedLists) {
      val uri = generatedLists.collectFirst { case (uri, lines) if lines == expected => uri }
        .getOrElse(sys.error(s"Incorrect paths or order for ${task.name}.$name"))
      val flag = "--" + name.replace('_', '-')
      assert(command.contains(s"$flag '${paths(uri)}'"), s"Check list argument for ${task.name}.$name")
    }
    for ((uri, path) <- paths if !listed(path)) {
      val quoted = "'" + path.replace("'", "'\"'\"'") + "'"
      assert(command.contains(quoted), s"Missing or incorrectly quoted path for $uri in ${task.name}")
    }
    assert(Process(Seq("bash", "-n", "-c", command)).! == 0, s"Invalid Bash in ${task.name}")
    val label = if (modes.contains(task.name)) s" $mode" else ""
    println(s"Cromwell 87 rendered ${task.name}$label (files=${paths.size}, lists=${generatedLists.size})")
  }
}
