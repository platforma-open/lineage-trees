---
'@platforma-open/milaboratories.lineage-trees.immcantation': patch
'@platforma-open/milaboratories.lineage-trees.block': patch
'@platforma-open/milaboratories.lineage-trees.kind': patch
'@platforma-open/milaboratories.lineage-trees.model': patch
'@platforma-open/milaboratories.lineage-trees.ui': patch
'@platforma-open/milaboratories.lineage-trees.workflow': patch
---

Run without Docker on backends that have no build tools. Run environment 0.1.3 lists only the locked R package versions in its offline repo, so restoring it links every package from its cache instead of upgrading alakazam and compiling it, which failed without `make`.

Update SDK dependencies (model and ui-vue 1.97, workflow-tengo 7.4).

Renamed to BCR Lineage Trees and no longer marked beta. The warning about V/J genes missing from one source can be closed.
