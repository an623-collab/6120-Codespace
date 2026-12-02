# GitHub Codespaces ♥️ Jupyter Notebooks

Welcome to your shiny new codespace! We've got everything fired up and running for you to explore Python and Jupyter notebooks.

You've got a blank canvas to work on from a git perspective as well. There's a single initial commit with what you're seeing right now - where you go from here is up to you!

Everything you do here is contained within this one codespace. There is no repository on GitHub yet. If and when you’re ready you can click "Publish Branch" and we’ll create your repository and push up your project. If you were just exploring then and have no further need for this code then you can simply delete your codespace and it's gone forever.

## Tonsil atlas scRNA-seq data

The paper's scRNA-seq data are available through Bioconductor's
[HCATonsilData](https://bioconductor.org/packages/release/data/experiment/html/HCATonsilData.html)
package. The retrieval script uses publication annotation version `2.0`,
downloads only the `epithelial` and `myeloid` RNA compartments, and never
requests `cellType = "All"`. Raw counts are exported as individual AnnData
`.h5ad` files; `processedCounts = FALSE` avoids downloading a second
processed-count matrix for each compartment. It uses a dedicated temporary
ExperimentHub cache and removes it when the script exits.

```bash
conda env create -f environment-tonsil-r.yml
conda run -n tonsil-r43 Rscript scripts/download_hcatonsil_rna.R
```

The compartment files and `compartments.tsv` are written to
`data/tonsil_atlas_v2/`. The manifest records annotation version and the
HCATonsilData package version. These two raw count matrices total about
29 MiB before H5AD conversion. See
`notebooks/tonsil_atlas_scanpy.ipynb` for the Scanpy workflow.
