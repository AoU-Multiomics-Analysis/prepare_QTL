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
    "SubsetPhasedVcf" -> Set("sample_list"),
    "MakePlink" -> Set("vcf", "sample_list", "qc")
  )
  assert(tasks.map(_.name).toSet == requiredFiles.keySet + "CollectQc", "Unexpected workflow tasks")

  // Test a remote source, a backend-localized stream input and explicit localization.
  val subsetCases = Seq(("stream_vcf", true), ("stream_vcf", false), ("vcf", false))
  for {
    task <- tasks
    (vcfInput, remote) <- if (task.name == "SubsetPhasedVcf") subsetCases else Seq(("", false))
  } {
    val optionalLocalization = task.inputs.collect {
      case i if i.parameterMeta.exists {
        case MetaValueElementObject(fields) => fields.get("localization_optional").contains(MetaValueElementBoolean(true))
        case _ => false
      } => i.name
    }.toSet
    val expectedOptional = if (task.name == "SubsetPhasedVcf") Set("stream_vcf") else Set.empty[String]
    assert(optionalLocalization == expectedOptional, s"Check localization_optional in ${task.name}")
    def inputUri(name: String): String =
      if (expectedOptional(name)) "gs://bucket/path/chr22.vcf.bgz" else "gs://bucket/" + name
    val prefix = if (task.name == "ValidateInputs") "RNA.v9" else "RNA.v9.mac22.maf0.01"
    val paths = mutable.Map.empty[String, String]
    val expectedLists = mutable.Map.empty[String, Vector[String]]
    val generatedLists = mutable.Map.empty[String, Vector[String]]
    def fixture(name: String, typ: WomType): WomValue = typ match {
      case WomSingleFileType =>
        val uri = inputUri(name)
        paths(uri) = if (remote && optionalLocalization(name)) uri
                     else "/localized/'quoted' \"double\" $(echo bad) `echo bad`; &/" + name
        WomSingleFile(uri)
      case o: WomOptionalType if o.memberType == WomSingleFileType && task.name == "SubsetPhasedVcf" =>
        WomOptionalValue(o.memberType, Option.when(name == vcfInput)(fixture(name, o.memberType)))
      case a: WomArrayType if a.memberType == WomSingleFileType =>
        // Manifest order can differ from sorted chromosome order.
        val members = Vector(22, 3).map(chr => fixture(s"chr$chr.$name", a.memberType))
        expectedLists(name) = members.map(m => paths(m.valueString))
        WomArray(a, members)
      case WomIntegerType => WomInteger(22)
      case WomFloatType => WomFloat(0.01)
      case WomStringType if name == "output_prefix" => WomString(prefix)
      case WomStringType if name == "billing_project" => WomString(if (remote) "test-project" else "")
      case WomBooleanType if name == "include_thresholds_in_prefix" => WomBoolean(true)
      case other => sys.error(s"Unexpected input $name of type $other")
    }
    val inputs = task.inputs.map(i => i -> fixture(i.name, i.womType)).toMap
    if (task.name == "CollectQc") {
      assert(expectedLists.keySet == Set("reports", "selected_lists"), "CollectQc requires two File arrays")
      assert(paths.contains("gs://bucket/sample_list"), "Missing requested sample list")
    } else {
      val expectedFiles = requiredFiles(task.name) ++ Option.when(vcfInput.nonEmpty)(vcfInput)
      assert(paths.keySet == expectedFiles.map(inputUri), s"Check File inputs for ${task.name}")
    }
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
    if (remote) {
      assert(command.contains("test-project"), "Missing billing project for the GCS reader")
    } else if (task.name != "SubsetPhasedVcf") {
      assert(command.contains(prefix), s"Missing output prefix in ${task.name}")
    }
    assert(generatedLists.size == expectedLists.size, s"Check task-local file lists in ${task.name}")
    for ((name, expected) <- expectedLists) {
      assert(generatedLists.values.exists(_ == expected), s"Incorrect paths or order for ${task.name}.$name")
    }
    val listed = expectedLists.values.flatten.toSet
    for ((uri, path) <- paths if !listed(path)) {
      val quoted = "'" + path.replace("'", "'\"'\"'") + "'"
      assert(command.contains(quoted), s"Missing or incorrectly quoted path for $uri in ${task.name}")
    }
    assert(Process(Seq("bash", "-n", "-c", command)).! == 0, s"Invalid Bash in ${task.name}")
    val mode = if (vcfInput.isEmpty) "" else s" via $vcfInput (remote=$remote)"
    println(s"Cromwell 87 rendered ${task.name}$mode (files=${paths.size}, lists=${generatedLists.size})")
  }
}
