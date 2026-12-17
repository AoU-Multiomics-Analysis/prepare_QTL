// Use WOMtool 87 to render commands from cloud inputs. Bash only checks syntax.
import java.nio.file.{Files, Paths}
import com.typesafe.config.ConfigFactory
import languages.wdl.draft3.WdlDraft3LanguageFactory
import scala.collection.mutable
import scala.sys.process._
import wom.WomFileMapper
import wom.callable.CommandTaskDefinition
import wom.expression.EmptyIoFunctionSet
import wom.types._
import wom.values._

object Beagle55WomRender extends App {
  val source = Files.readString(Paths.get(args.headOption.getOrElse("."), "workflows/genotype/beagle55.wdl"))
  val factory = new WdlDraft3LanguageFactory(ConfigFactory.parseString("enabled = true"))
  val bundle = factory.getWomBundle(source, None, "", List.empty, List(factory))
    .fold(errors => sys.error(errors.toString), identity)
  val tasks = bundle.allCallables.values.collect { case t: CommandTaskDefinition => t }
  assert(tasks.nonEmpty, "No tasks found")

  for (task <- tasks; usePanel <- List(false, true)) {
    val present = if (usePanel) Set("genetic_map_archive", "bed", "bim", "fam", "genetic_map", "reference_panel")
                  else Set("pgen", "pvar", "psam")
    val paths = mutable.Map.empty[String, String]
    def fixture(name: String, typ: WomType): WomValue = typ match {
      case WomSingleFileType =>
        val uri = "gs://bucket/" + name
        paths(uri) = "/localized/'quoted' \"double\" $(echo bad) `echo bad`; &/" + name
        WomSingleFile(uri)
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
    val command = task.instantiateCommand(inputs, new EmptyIoFunctionSet, localize)
      .toEither.fold(errors => sys.error(errors.toString), _.commandString)
    assert(paths.nonEmpty && !paths.keys.exists(uri => command.contains(uri)), s"Check localization in ${task.name}")
    for ((uri, path) <- paths) {
      val quoted = "'" + path.replace("'", "'\"'\"'") + "'"
      assert(command.contains(quoted), s"Missing or incorrectly quoted path for $uri in ${task.name}")
    }
    assert(Process(Seq("bash", "-n", "-c", command)).! == 0, s"Invalid Bash in ${task.name}")
    println(s"Cromwell 87 rendered ${task.name} (files=${paths.size}, panel=$usePanel)")
  }
}
