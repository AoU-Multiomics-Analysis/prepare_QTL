// Use WOMtool 87 to render commands from cloud inputs. Bash only checks syntax.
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

object Beagle55WomRender extends App {
  val source = Files.readString(Paths.get(args.headOption.getOrElse("."), "workflows/genotype/beagle55_plink.wdl"))
  val factory = new WdlDraft3LanguageFactory(ConfigFactory.parseString("enabled = true"))
  val bundle = factory.getWomBundle(source, None, "", List.empty, List(factory))
    .fold(errors => sys.error(errors.toString), identity)
  val tasks = bundle.allCallables.values.collect { case t: CommandTaskDefinition => t }
  assert(tasks.exists(_.name == "MergePlink"), "Missing MergePlink")

  for (task <- tasks; usePanel <- List(false, true)) {
    val present = if (usePanel) Set("bed", "bim", "fam", "reference_panel")
                  else Set("pgen", "pvar", "psam")
    val paths = mutable.Map.empty[String, String]
    val chromosomes = Vector(22, 3)
    val expectedLists = mutable.Map.empty[String, Vector[String]]
    val generatedLists = mutable.Map.empty[String, Vector[String]]
    def fixture(name: String, typ: WomType): WomValue = typ match {
      case WomSingleFileType =>
        val uri = "gs://bucket/" + name
        paths(uri) = "/localized/'quoted' \"double\" $(echo bad) `echo bad`; &/" + name
        WomSingleFile(uri)
      case a: WomArrayType if a.memberType == WomSingleFileType =>
        val members = chromosomes.map(chr => fixture(s"chr$chr.${name.stripSuffix("s")}", a.memberType))
        expectedLists(name) = members.map(m => paths(m.valueString))
        WomArray(a, members)
      case a: WomArrayType if name == "chromosomes" && a.memberType == WomIntegerType =>
        WomArray(a, chromosomes.map(WomInteger(_)))
      case o: WomOptionalType =>
        WomOptionalValue(o.memberType, Option.when(present(name))(fixture(name, o.memberType)))
      case WomIntegerType => WomInteger(22)
      case WomBooleanType => WomBoolean(usePanel)
      case other => sys.error(s"Unexpected input $name of type $other")
    }
    val inputs = task.inputs.map(i => i -> fixture(i.name, i.womType)).toMap
    // Let Cromwell decide when to localize. A premature File-to-String cast loses the path.
    def localize(v: WomValue): WomValue = WomFileMapper.mapWomFiles(f =>
      WomSingleFile(paths.getOrElse(f.value, f.value)))(v).get
    // Capture write_lines output. The command must also localize the generated File.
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
    assert(paths.nonEmpty && !paths.keys.exists(uri => command.contains(uri)), s"Check localization in ${task.name}")
    if (task.name == "ValidateManifest") {
      assert(paths.contains("gs://bucket/genetic_map_archive"), "Missing GRCh38 ZIP")
    }
    if (task.name == "ExportPlink" || task.name == "PhaseAndImpute") {
      assert(paths.contains("gs://bucket/genetic_map"), s"Missing map for ${task.name}")
    }
    if (task.name == "MergePlink") {
      assert(expectedLists.keySet == Set("pgens", "pvars", "psams"), "Expected three PLINK File arrays")
      assert(command.contains(chromosomes.mkString(" ")), "Incorrect chromosome order")
      assert(!command.contains("gs://"), "Cloud URI in the merge command")
      assert(generatedLists.size == expectedLists.size, "Expected three task-local file lists")
      assert(!generatedLists.values.flatten.exists(_.contains("gs://")), "Cloud URI in a merge list")
      for ((name, expected) <- expectedLists) {
        assert(generatedLists.values.exists(_ == expected), s"Incorrect paths or row order for $name")
      }
    }
    val listed = expectedLists.values.flatten.toSet
    for ((uri, path) <- paths if !listed(path)) {
      val quoted = "'" + path.replace("'", "'\"'\"'") + "'"
      assert(command.contains(quoted), s"Missing or incorrectly quoted path for $uri in ${task.name}")
    }
    assert(Process(Seq("bash", "-n", "-c", command)).! == 0, s"Invalid Bash in ${task.name}")
    println(s"Cromwell 87 rendered ${task.name} (files=${paths.size}, panel=$usePanel)")
  }
}
