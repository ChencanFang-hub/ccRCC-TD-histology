# Data and model access

[Table S1](reproduce/TableS1/source/) lists the accession, release or original article for each dataset and describes its role in the study. The numerical reproduction scripts read processed tables in this repository. Slide inference additionally needs authorized input features.

## Cohorts

- Molecular data and slides for TCGA-KIRC are available through the [Genomic Data Commons](https://portal.gdc.cancer.gov/projects/TCGA-KIRC). The [Imaging Data Commons](https://portal.imaging.datacommons.cancer.gov/) also provides the slides used for the pathology fields.
- For CPTAC-ccRCC, see the [Proteomic Data Commons](https://pdc.cancer.gov/), [Genomic Data Commons](https://portal.gdc.cancer.gov/) and [CPTAC-CCRCC imaging collection](https://www.cancerimagingarchive.net/collection/cptac-ccrcc/). The worked example uses the developers' feature file corresponding to slide C3L-00004-21.
- The BioImage Archive hosts the [SORCE](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD2453), [Korean](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD2452) and [Scottish](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD2454) series.
- For trial biomarkers, consult the [original studies listed in Table S1](reproduce/TableS1/source/advanced_disease.tsv). For TJ-RCC, use the published processed data. Follow the applicable repository or investigator access terms for individual records. The numerical files omit the original patient linkage keys, restricted patient records and raw slides.

## H&E TD and H&E Angio26

Request the [UNI2-h encoder](https://huggingface.co/MahmoodLab/UNI2-h) for local feature extraction or the [precomputed features](https://huggingface.co/datasets/MahmoodLab/UNI2-h-features) for TCGA and CPTAC. Apply directly with your institutional account and follow the provider's gated, noncommercial academic access terms (CC BY-NC-ND 4.0 and the provider's conditions). Do not redistribute model files or feature archives. The [example](README.md#one-public-slide) requires only the specified HDF5 file.

The study provides its own frozen regression coefficients, tissue classifier and aggregate alignment reference. No upstream encoder weights or feature vectors are packaged here.

## Separate morphologic analyses

The following resources were used to derive measurements of tissue compartments, vessels and nuclei. The joint slide scores do not require them.

| Resource | Access and use |
| --- | --- |
| [CONCH v1.5](https://huggingface.co/MahmoodLab/conchv1_5) | Request individual access for tissue classification and follow the provider's academic, noncommercial terms and CC BY-NC-ND 4.0 conditions. |
| [DLAngio](https://github.com/Rajaram-Lab/dl-angio-from-hne) | Obtain the vessel checkpoint `MixedSimple_UNetResnet_E7.pt` from the [authors' model record](https://doi.org/10.5281/zenodo.14008282). Follow the terms for that record separately from the code. Confirm any unlisted rights with the authors. |
| [HoVer-Net](https://github.com/vqdang/hover_net) | Follow the authors' pretrained model links for nuclear segmentation. The repository supplies its code under MIT. Check the terms for the chosen checkpoint separately. |

Obtain each resource directly. This repository grants no rights to third-party weights, images or participant records. Keep local manifests, derivatives and access credentials outside the release.
