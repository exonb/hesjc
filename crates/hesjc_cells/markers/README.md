# Marker files

One YAML per tissue and species, a `types:` map of type name -> marker genes, used by the
assignment (`assign`) and by the page of a clustering (dot-plot genes and type order). A panel is given by its name
(`human_pbmc`) or as the path of an own file. Gene symbols as in the matrices: mouse
`Pecam1`, human `PECAM1`.

Rules the files follow:

* Each type gets 3-8 genes that are high in that type and low in the others present in the tissue; broadly expressed
  or state genes (cycling, stress, interferon) are left out, since the model reads every marker as "over-expressed in
  this type".
* A gene may mark several related types (`Ptprc` for every immune type, `Cdh5` for every endothelial type); the
  model then separates them by the genes they do not share.
* A type whose markers are high in nearly all cells around it cannot be told by over-expression (capillary
  endothelium among endothelial cells): give it an empty list, `Capillary: []`; it is then the baseline type, the cells
  that over-express none of the other lists. At most one such type per level (the broad level already has `Other`).
* Types not listed fall into the marker-less `Other` type that the assignment adds; a large `Other` share, or a cluster
  that is mostly `Other`, means the file misses a population: read that cluster's top genes and add a type.
* Two levels where the tissue needs it: `subtypes:` maps (`TYPE:` -> subtype: [genes]) are fitted a second time on the
  cells assigned to TYPE only, so the lineage genes need not be repeated and a subtype marker only has to separate
  the subtypes of that type (e.g. MHC-II genes among macrophages). Output `<out>.subtypes.csv`; the page shows a
  `subtype` category ("TYPE: SUBTYPE") and the subtype markers after their type in the dot plot.

| file | tissue | level |
|---|---|---|
| mouse_heart.yml | heart | broad (tested on four heart sets) + subtypes of macrophage, monocyte, endothelium |
| mouse_brain.yml | brain | broad |
| mouse_kidney.yml | kidney | broad |
| mouse_liver.yml | liver | broad |
| mouse_lung.yml | lung | broad |
| mouse_immune.yml | spleen, blood, bone marrow, lymph node | broad |
| mouse_skeletal_muscle.yml | skeletal muscle | broad |
| mouse_adipose.yml | adipose tissue | broad |
| mouse_intestine.yml | small intestine / colon | broad |
| human_heart.yml | heart | broad (checked on the Heart Cell Atlas v2, 704k cells; atrial / ventricular cardiomyocytes by chamber genes) + subtypes of macrophage, endothelium |
| human_brain.yml | brain | broad |
| human_kidney.yml | kidney | broad |
| human_liver.yml | liver | broad |
| human_lung.yml | lung | broad |
| human_pbmc.yml | blood (PBMC) | broad |

Only `mouse_heart.yml` and `human_heart.yml` have been run on data; the others are starting points from the cell-atlas literature and
should be checked on the first data set of each tissue (dot plot: every type's own markers on the diagonal, no
cluster mostly `Other`).
