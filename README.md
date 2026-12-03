# CRAVE
Contrasts-based Resource for Analysis, Visualisation, and Exploration

## Abstract
CRAVE enables exploration of single contrasts between a pair of conditions in a biological experiment as well as analysis of trends across contrasts.

## Evaluation
[DDRcs](https://sjlab.cruk.cam.ac.uk/ddrcs/), the DNA damage response CRISPR screen explorer, runs on CRAVE. Visit it to evaluate features without
deploying. DDRcs may be kept a few versions behind this repo and has some features disabled.

## Deployment
CRAVE can be deployed as a Docker container or natively in Rshiny.

### Docker Compose (recommended)
Clone this repo and navigate into it.
```
git clone https://github.com/SimonLammmm/crave.git
cd crave
```
Run CRAVE with Docker Compose
```
docker compose up -d
```
A preview of CRAVE is now accessible at http://localhost:8080.

Customise CRAVE by copying the shiny-server/config.example.R file as config.R and editing it. Update the docker-compose.yml file with any additional bind mounts you need.

### Docker
Clone this repo and navigate into it.
```
git clone https://github.com/SimonLammmm/crave.git
cd crave
```
Build the Docker image.
```
cd docker
docker build -t crave:latest .
```
Run CRAVE with Docker
```
docker run --rm crave:latest -v "./shiny-server/config.example.R:/app/config.R" -v "./example-dataset/data/:/data/dataset-1/" -p 8080:3838
```
A preview of CRAVE is now accessible at http://localhost:8080.

Customise CRAVE by copying the shiny-server/config.example.R file as config.R and editing it. At runtime, bind mount that instead of config.example.R. Adjust the command with any additional bind mounts you need.

### Rshiny
Run in native Rshiny on your local machine.
Clone this repo and navigate into it.
```
git clone https://github.com/SimonLammmm/crave.git
cd crave
```
Copy the shiny-server/config.example.R file as shiny-server/config.R.
```
cp shiny-server/config.example.R shiny-server/config.R
```
Install the dependencies listed in `shiny-server/R/00_packages.R`:
`CRAVE_PKGS_EAGER`, plus `CRAVE_PKGS_LAZY` if you want every tab, plus
`CRAVE_PKGS_INSTALLED_ONLY` — which CRAVE never loads itself but which
`data.table::fread()` needs in order to read the gzipped metadata files. Then run
Rshiny.
```
Rscript -e "shiny::runApp('shiny-server')"
```
A preview of CRAVE is now accessible at http://localhost:3838.

Customise CRAVE by editing the shiny-server/config.R file.

## Configuration
CRAVE ships with an example config file at `shiny-server/config.example.R`. Use
this file to point to CRAVE-compatible datasets, the Exorcise image if using, and
to enable and disable modules. Instructions are in the `config.example.R` file.

### Guide libraries (optional)
Set `guides = TRUE` for a dataset to add the Guides and Libraries tabs, which
show the guides behind its screens. They read two further files from the dataset
directory, beyond the `database.db` and metadata every dataset carries. Both are
optional: without them CRAVE runs exactly as before, with the two tabs
unavailable.
```
guideLibrary.db     every guide in every library the dataset uses: sequence,
                    PAM, target, genomic alignment, assembly, chemistry,
                    organism and gene type
libraries.txt.gz    one row per library: guide length, guide and target counts,
                    species, chemistry, PAM, and the citation, lab, source link
                    and reference for it
```
CRAVE reads `guideLibrary.db` on the first visit to the Guides tab, and again
from Correlate when you filter guides by target, assembly, PAM, library,
chemistry or organism; `libraries.txt.gz` is rendered as the Libraries tab.

Both are produced by `exorcise-guides`, from a directory of libraries that
[Exorcise](https://github.com/SimonLammmm/exorcise) has annotated:
```
exorcise-guides --lib-dir lib/ --out-dir <this dataset directory> \
  --genetypes genetypes.tsv.gz --new-db
```
Two things are worth knowing before you enable it. `libraries.txt.gz` must be
UTF-8, because it is read as UTF-8 and anything else renders as mojibake in the
Libraries tab. And `guideLibrary.db` is large — about 2.6 GB for 207 libraries —
so a deployment short of disk, or one that does not need the Guides tab, can
simply leave both files out.

What CRAVE requires of the two files is under
[Implementation notes](#implementation-notes), at the end of this file.

## Example data
The `example-dataset/` shipped with CRAVE is loaded when you run CRAVE out of the
box in Docker compose. Use this to demonstrate the features on CRAVE for evaluation.

The `example-analysis/` folder contains Exorcise commands to create your own CRAVE-
compatible dataset. CRAVE ships with example input files to demonstrate running
Exorcise. To run them on your own files, you'll need a counts matrix and an
experimental design .xlsx workbook, in the format provided in the example files.

### example-dataset/
Contains a subset of the DDRcs dataset.
```
  30 comparisons   15 experiments   12 cell lines   8 libraries
  24 treated-versus-untreated contrasts: olaparib, talazoparib, cisplatin,
     etoposide and camptothecin, in wild-type and in knockout backgrounds
   6 essentialomes from those same experiments
1500 genes       MAGeCK, DrugZ and (for the essentialomes) Chronos
 220 ontology rows over nine DNA repair classes
```

### example-analysis/
A self-contained worked example of how to create your own CRAVE-compatible
database using the [Exorcise](https://github.com/SimonLammmm/exorcise) Docker image.

```
docker pull simonlammmm/exorcise:latest
```
CRAVE ships with these example files.
```
example.counts.tsv.gz   a published olaparib screen, downsampled
example.xlsx            the experimental design: samples, contrasts, analyses
commands.txt            the two Exorcise commands that turn one into the other
results/                what exorcise-analyse wrote: DrugZ scores per contrast,
                        and the tabulator's combined table
data/                   the CRAVE dataset exorcise-database built from those
```

## Submitting and managing data

If enabled in `config.R`, **Submit** and **Manage** tabs are enabled and wrap
[Exorcise](https://github.com/SimonLammmm/exorcise) analysis and database features,
starting from a counts matrix. These tabs write to datasets attached via
options in your `config.R`. Enable the two tabs and name a Docker image in
`exorcise_docker`.

- **Submit** takes a counts matrix and an experimental design workbook, runs the
  analyses the workbook asks for — MAGeCK, DrugZ, Chronos, or a manual table —
  and adds the results to a dataset. It also hands back the raw output of those
  analyses, as described below.
- **Manage** relabels a dataset's metadata, rebuilds an experiment from a
  corrected workbook, and removes experiments.

Don't turn this feature on in deployment environments where you don't trust the
users, such as over the internet. CRAVE doesn't authenticate users, so any user
can access these tabs if they're enabled.

Analyses run detached, so a long run does not block the app, and one job
at a time per dataset. Closing the tab or browser does not stop a job.

## Implementation notes

### The guide library files
What CRAVE requires of `guideLibrary.db` and `libraries.txt.gz`, for anyone
generating them by means other than `exorcise-guides`. Neither file is validated
at start-up: one that is missing, unreadable or short of a column is reported on
the tab that needed it, and the rest of CRAVE is unaffected.

**Which tabs appear.** `guides = TRUE` is necessary but not sufficient. Each tab
appears only if its own file is present, so a dataset carrying only
`libraries.txt.gz` gets the Libraries tab and no Guides tab. Both tabs are
app-wide rather than per-dataset: with several datasets loaded, the first one
that has these files supplies them.

**`libraries.txt.gz`** is a gzipped, tab-separated, UTF-8 table with a header
row. Eleven columns are required by name (`shiny-server/R/14_mod_tables.R`);
others are ignored, and a missing one leaves the tab naming what it could not
find in place of the table.
```
Library             Species                Source link
Guide length        CRISPR chemistry       Reference
Number of guides    PAM                    Citation
Number of targets                          Lab
```
`Source link` and `Reference` are not columns on screen: whichever of the two
looks like a URL turns the library's name into a link, and `Reference` also
links the `Citation` text. Nothing repairs an encoding — `readTableGlob()` reads
the file as UTF-8 and mis-encoded bytes reach the browser as typed.
`exorcise-guides` also normalises library names to NFC, so that a library whose
name carries an accent is one library across both files rather than two.

**`guideLibrary.db`** is SQLite with a single table, `guideLibrary`, whose nine
columns are read by name:
```
Sequence   PAM   Target   Alignment   Assembly   Library   Chemistry
Organism   "Gene Type"
```
`Target`, `Assembly`, `PAM`, `Library` and `Organism` fill the sidebar pickers
with one `SELECT DISTINCT` each on the first visit to the tab, so they can hold
anything. Three columns cannot, because the sidebar offers a fixed list and a
value outside it is unreachable (`shiny-server/R/15_mod_guides.R`):

- `Gene Type` — Protein-coding, Non-coding RNA, Pseudogene, Base edit, Array,
  Other, Non-targeting
- `Chemistry` — Knockout, Interference, Activation, Cytosine base editor,
  Adenine base editor
- `Alignment` — the Chromosomes filter matches the prefixes `chr1:` through
  `chr22:`, `chrX:` and `chrY:`, so an alignment written any other way can be
  returned by a query but not filtered for

Two indexes are expected in the file as it ships:
```
crave_idx_guide_target    guideLibrary (Target, Library)
crave_idx_guide_library   guideLibrary (Library)
```
Unlike `database.db`, where CRAVE builds its own `crave_idx_stat_*` indexes the
first time it loads a dataset, nothing is built here: the guide library is
opened read-only and queried as it stands. Without those two, a lookup by target
or by library scans the whole table — 15 million rows in a 207-library build.
The other pickers scan it whatever indexes exist, which is why their
`SELECT DISTINCT`s are run once per process and then shared by every session.
`exorcise-guides --reindex` adds either index to a database that lacks it.

See CHANGELOG.md to see what changed in this release.
