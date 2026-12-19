# Terra file paths: rules and failure record

## Default argument interface

Use typed WDL inputs, safely quoted named command-line arguments, and task-local
file lists for file arrays. Do not use a JSON wrapper by default to pass script
arguments. WDL handles localization and output collection; scripts read their
arguments. JSON remains suitable for structured data and output manifests.

`FilterCellTypeBeds` now uses named arguments and a BED-path list. The list is
created with `write_lines(cell_type_beds)` in the command placeholder, then copied
to a task-local file. Do not move it to workflow scope or wrap the generated File
in `sub`. File paths must not contain embedded newline characters in this interface.
The JSON example below records the earlier failure; it is not the current design.

## Incident: generated reference-filter config, 2026-09-05

`FilterCellTypeBeds` failed before reading the BED files. R tried to open:

```text
gs://<bucket>/<submission>/call-FilterCellTypeBeds/write_json_<hash>.tmp
```

The error was `cannot open the connection` / `No such file or directory`.
This was a path-handling defect, not a missing BED or invalid expression scale.

The command contained this expression:

```wdl
'~{sub(write_json(filter_config), "'", "'\"'\"'")}'
```

`write_json` returns a new File. In managed Cromwell, its path can be a cloud URI.
The outer `sub` converts that File to a String before final command-placeholder
file mapping. R then receives the cloud URI instead of the localized filename.

Keep the generated result File-typed:

```wdl
'~{write_json(filter_config)}'
```

The shell quotes remain outside the WDL expression. They do not change its type.
For this task, the file is a Cromwell-generated temporary name. Input filenames
remain safely serialized inside JSON rather than inserted into shell syntax.
If a different backend permits shell-special characters in generated execution
paths, verify a safe quoting strategy on that backend; do not reintroduce a
string conversion around the generated File.

## Filtered BED output discovery, 2026-09-06

A Terra `PrepareScatterInputs` localization attempt reported that a filtered
eosinophil BED object did not exist at the requested `outputs/beds/` cloud path.
The available log does not show whether the file was absent or uploaded under
a different path. Do not interpret this as a failure of the expression model.

Declare generated BEDs with `glob("outputs/beds/*.filtered.bed.gz")` in the
filter task output block. Do not derive the downstream File array by reading
task-relative strings from `filtered_beds.txt`. That text file can remain an R
output for diagnostics, but it is not the WDL file-discovery interface.

The inventory remains metadata for cell labels, dimensions, and validation.
For each validated slug, the QTL scatter selects the actual filtered File whose
basename is `<slug>.filtered.bed.gz`. The selected File retains its Cromwell
cloud URI and is localized by the eQTL task. No cloud path is reconstructed from
the inventory, and glob order need not equal inventory order.

The nested WDL scatter performs only filename matching; it launches no extra
VM tasks. Missing matches fail rather than selecting another cell type. The
existing inventory validation rejects duplicate basenames and mismatched sets.

`tests/test_filtered_bed_outputs.py` checks actual glob discovery through a
simulated task-output collector, stale text paths, preserved cloud File values,
and reversed file/metadata order. These local tests do not prove Terra output
transfer behavior. A complete Terra run is still required to confirm this fix.

## Three separate boundaries

1. **Workflow scope:** Terra's workflow engine need not have a local filesystem.
   Do not call file-writing functions in workflow declarations, call inputs,
   scatter/conditional expressions, or outputs.
2. **Incoming task Files:** preserve File types, including fields in structs.
   For configurations that contain paths to files the task must open, serialize
   during command rendering, after input localization. Cromwell does not rewrite
   cloud paths embedded in the contents of an already-written JSON or text file.
3. **Newly generated command Files:** a command-time writer returns a File that
   still needs final path mapping. Pass that result directly to the placeholder.
   Do not wrap it in `sub`, concatenation, or another string-producing operation.

Escaping an existing File identifier at command-time lookup and wrapping a newly
generated File are not equivalent: the existing identifier is mapped on lookup;
the newly generated File did not exist at that point.

Cloud URLs intentionally recorded in final manifests are metadata, not local
filenames. Preserve those URLs as strings. This exception does not authorize
passing them to local-only R readers.

## QTL manifest inventory failure, 2026-09-09

`PrepareCellTypeEqtlWorkflow.BuildQtlManifest` passed an upstream `gs://` inventory
path to `read_tsv`. Both inventory inputs were declared as `File`, but task
declarations used `write_lines([source_bed_inventory])` and
`write_lines([filtered_bed_inventory])` before localization. Cromwell localized
the generated text files without rewriting the cloud paths in their contents.

The task now obtains both inventory paths during command rendering, with shell
quoting, and passes them as named CLI arguments. It rejects unresolved cloud
URIs and unreadable files before R starts. Output BED and report URLs remain
String metadata because the manifest records these paths without opening them.
The fix changes WDL only; the existing container can run it.

The manifest regression test now evaluates task declarations with cloud File
values before localizing inputs. The real R task reproduced the reported error
before the fix. Tests also cover shell-special characters, both unreadable
inventories, generated metadata file localization, and unchanged output URLs.
These local checks do not replace a complete Terra run. This fix has not been
tested on Terra.

## Why the old tests passed

The regression helper localized incoming cloud Files, but its writer returned
local filenames. Converting those filenames to Strings did not make the test
fail. Womtool syntax validation also cannot detect this runtime path defect.

`tests/cell_type_specific_expression/test_reference_filter_wdl.py` now checks
the named arguments and generated BED list. It verifies that the generated list
remains File-typed and maps it to a local file. It checks present and absent
reference inputs, quoted paths, and the real R commands with localized files.

These are local regression tests, not a complete Terra execution. This correction
must still be checked in a user-approved Terra run. Do not claim it was tested
on Terra based only on MiniWDL, Womtool, or container tests.

## Phased VCF output upload failure

The first chromosome 22 window had no sites. The extraction script wrote
`chr22.part0.qc.tsv`, but Terra tried to upload `.qc.tsv`. The upload failed.
The same filename error also affected windows with sites and whole chromosomes.

The WDL used a `String stem` output to build three `File` outputs. With only
task inputs available, Cromwell evaluated the filename prefix as an empty
string. Each file now gets its name directly from the task inputs.

The [Cromwell test](../tests/genotype/test_phased_vcf_wom_render.scala)
uses `evaluateFiles` to check the upload paths before execution. The
[task tests](../tests/genotype/test_phased_vcf_to_plink.py) check that the
command writes the expected files. In a Terra run, check the task status
after upload. The script prints `progress=100%` before upload starts.

## Cromwell source references

- [Identifier lookup maps incoming File values](https://github.com/broadinstitute/cromwell/blob/87/wdl/transforms/new-base/src/main/scala/wdl/transforms/base/linking/expression/values/LookupEvaluators.scala)
- [write_json returns a File; sub returns a String](https://github.com/broadinstitute/cromwell/blob/87/wdl/transforms/new-base/src/main/scala/wdl/transforms/base/linking/expression/values/EngineFunctionEvaluators.scala)
- [File mapping preserves the distinction from strings](https://github.com/broadinstitute/cromwell/blob/87/wom/src/main/scala/wom/WomFileMapper.scala)
