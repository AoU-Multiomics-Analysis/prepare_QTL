// Render with Cromwell 87. Verify incoming Files and task-generated file lists separately.
import java.nio.file.{Files, Paths}
import com.typesafe.config.ConfigFactory
import languages.wdl.draft3.WdlDraft3LanguageFactory
import scala.collection.mutable
import scala.concurrent.Future
import scala.sys.process._
import wom.WomFileMapper
import wom.callable.CommandTaskDefinition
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
    "SubsetPhasedVcf" -> Set("vcf", "sample_list"),
    "MakePlink" -> Set("vcf", "sample_list", "qc")
  )
  assert(tasks.map(_.name).toSet == requiredFiles.keySet + "CollectQc", "Unexpected workflow tasks")

  for (task <- tasks) {
    val prefix = if (task.name == "ValidateInputs") "RNA.v9" else "RNA.v9.mac22.maf0.01"
    val paths = mutable.Map.empty[String, String]
    val expectedLists = mutable.Map.empty[String, Vector[String]]
    val generatedLists = mutable.Map.empty[String, Vector[String]]
    def fixture(name: String, typ: WomType): WomValue = typ match {
      case WomSingleFileType =>
        val uri = "gs://bucket/" + name
        paths(uri) = "/localized/'quoted' \"double\" $(echo bad) `echo bad`; &/" + name
        WomSingleFile(uri)
      case a: WomArrayType if a.memberType == WomSingleFileType =>
        // Manifest order can differ from sorted chromosome order.
        val members = Vector(22, 3).map(chr => fixture(s"chr$chr.$name", a.memberType))
        expectedLists(name) = members.map(m => paths(m.valueString))
        WomArray(a, members)
      case WomIntegerType => WomInteger(22)
      case WomFloatType => WomFloat(0.01)
      case WomStringType if name == "output_prefix" => WomString(prefix)
      case WomBooleanType if name == "include_thresholds_in_prefix" => WomBoolean(true)
      case other => sys.error(s"Unexpected input $name of type $other")
    }
    val inputs = task.inputs.map(i => i -> fixture(i.name, i.womType)).toMap
    if (task.name == "CollectQc") {
      assert(expectedLists.keySet == Set("reports", "selected_lists"), "CollectQc requires two File arrays")
      assert(paths.contains("gs://bucket/sample_list"), "Missing requested sample list")
    } else {
      assert(paths.keySet == requiredFiles(task.name).map("gs://bucket/" + _), s"Check File inputs for ${task.name}")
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
    assert(paths.nonEmpty && !paths.keys.exists(command.contains(_)), s"Check localization in ${task.name}")
    if (task.name != "SubsetPhasedVcf") {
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
    println(s"Cromwell 87 rendered ${task.name} (files=${paths.size}, lists=${generatedLists.size})")
  }
}
