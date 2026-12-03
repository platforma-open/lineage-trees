---
"@platforma-open/milaboratories.lineage-trees.block": patch
"@platforma-open/milaboratories.lineage-trees.model": patch
"@platforma-open/milaboratories.lineage-trees.ui": patch
---

Build on SDK 1.96.1, so a table with linked columns no longer fails when the project holds an experiment design. The older SDK read every result-pool export as a column, and a design has no axes.
