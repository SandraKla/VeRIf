# Shiny App: VeRIf

![](https://img.shields.io/github/stars/SandraKla/VeRIf.svg)
![](https://img.shields.io/github/forks/SandraKla/VeRIf.svg)

![](https://img.shields.io/github/license/SandraKla/VeRIf.svg)
![](https://img.shields.io/github/last-commit/SandraKla/VeRIf.svg)
![](https://img.shields.io/github/languages/count/SandraKla/VeRIf.svg)
![](https://img.shields.io/github/v/release/SandraKla/VeRIf.svg)

This Shiny App is for the verification of reference limits from routine laboratory results with *reflimR* and *refineR*.

## Installation 

**Method 1:**
Use the function ```runGitHub()``` from the package [shiny](https://cran.r-project.org/web/packages/shiny/index.html):

```bash
if("shiny" %in% rownames(installed.packages())){
  library(shiny)} else{install.packages("shiny")
  library(shiny)}
runGitHub("VeRIf", "SandraKla")
```

**Method 2:**
Download the ZIP file for this Shiny App. Unzip the file and set your working directory to the path of the folder.
The package [shiny](https://cran.r-project.org/web/packages/shiny/index.html) (≥ 1.11.0) must be installed before using the Shiny App:

```bash
# Test if shiny is installed:
if("shiny" %in% rownames(installed.packages())){
  library(shiny)} else{install.packages("shiny")
  library(shiny)}
```
And then start the Shiny Appwith the following code:
```bash
runApp("app.R")
```

<img src="www/shiny.png" align="center"/>

The package [reflimR](https://cran.r-project.org/web/packages/reflimR/index.html) (≥ 1.1.0), [refineR](https://cran.r-project.org/web/packages/refineR/index.html) (≥ 2.0.0), [mclust](https://cran.r-project.org/web/packages/mclust/index.html) (≥ 6.1.2), [DT](https://cran.r-project.org/web/packages/DT/index.html) (≥ 0.33), [readxl](https://cran.r-project.org/web/packages/readxl/index.html) (≥ 1.4.5), [rhandsontable](https://cran.r-project.org/web/packages/rhandsontable/index.html) (≥ 0.3.8), [rpart](https://cran.r-project.org/web/packages/rpart/index.html) (≥ 4.1.24), [rpart.plot](https://cran.r-project.org/web/packages/rpart.plot/index.html) (≥ 3.1.4), [shinycssloaders](https://cran.r-project.org/web/packages/shinycssloaders/index.html) (≥ 1.1.0) and [shinydashboard](https://cran.r-project.org/web/packages/shinydashboard/index.html) (≥ 0.7.2) are downloaded or imported when starting this app. The used [R](https://www.r-project.org) version must be ≥ 4.5.2.

## Demo dataset
This Shiny App starts without data. Click **Demo Data** in the *Input* tab to load the *livertests* example from the [UC Irvine Machine Learning Repository](https://archive.ics.uci.edu/ml/datasets/HCV+data). Available stored limits fill **from** and **to**, update automatically with analyte or sex changes, and enable **Target reference interval** by default. If no shared limits exist for **Female & Male**, select **Female** or **Male**, or enter your own limits and click **Apply**. The reference intervals in *targetvalues* come from [Clinical Laboratory Diagnostics](https://www.clinical-laboratory-diagnostics.com) by Lothar Thomas, MD.

Next to **Demo Data** in the *Input* tab, **Download Demo Data** exports the complete `reflimR::livertests` dataset, and **Download Target Values** exports `reflimR::targetvalues`.

**Reset Input** reloads the Shiny App with a fresh session: uploaded data, table edits, analyte labels, units and results are cleared, all settings return to their defaults, and demo data remain unloaded.

## New data
These columns should be used for new data:

* **Category**:   Group used to filter the data, for example cohort, method or instrument. Name the column `Category`.
* **Age**:        Age in years
* **Sex**:        For example "m" for male and "f" for female
* **Value**:      Column name is the analyte name, values are the laboratory measures

**File upload:** Choose a CSV or Excel (`.xls` or `.xlsx`) file with column headers. For Excel files with multiple worksheets, select the sheet to import. Columns may be in any order; include age, sex and at least one laboratory parameter. CSV files must use semicolons (`;`) between values and commas (`,`) for decimals. After upload, check the age and sex column assignments and map the female/male values. Files are used directly, without clicking **Submit**. Example files: [CSV template](https://github.com/SandraKla/VeRIf/tree/main/www/template.csv) and [Excel template](https://github.com/SandraKla/VeRIf/blob/main/www/template.xlsx).

**Editable table:** Enable **Editable table** and enter or paste values into the existing `Category`, `Age`, `Sex` and `Analyte` columns. Use `f` for female and `m` for male; use one category for all rows if no grouping is needed. Click **Submit** after adding or changing data to apply it. Uncheck **Editable table** to return to the previously selected file or demo dataset, or to an empty input if neither was selected.

## Usage

The left sidebar controls the laboratory parameter, category, sex and age range used throughout the analysis. Sidebar inputs and analysis tabs are enabled only while usable data are loaded.

Enable **Target reference interval** to verify the **from** and **to** limits. **Apply** validates both custom limits together. A valid interval enables **Target reference interval** and turns off **Compare reflimR and refineR** or you can also reuse the reference interval estimated in the *refineR* tab.

The tabs provide the following functions:

* **Input**: Upload a CSV, XLS or XLSX dataset, map the age and sex columns and the female/male values, or paste data into the editable table. Review the resulting dataset in **Table**.
* **Table**: Inspect, search, sort and export the filtered dataset with row numbers, its calculated reference interval (RI) and a zlog value for every result.
* **Plots**: Inspect the relationship between age, sex and the selected laboratory parameter.
* **reflimR**: Estimate a reference interval or verify selected target values with the `reflim()` function. The plot can display equivalence limits (EL) or uncertainty margins (UM).
* **refineR**: Perform a follow-up indirect reference interval estimation. The resulting limits can be selected in the sidebar and re-verified with *reflimR*.
* **mclust**: Examine the data with a Gaussian mixture model. The number of clusters can be selected automatically or entered manually. The distribution calculated by reflimR is selected automatically.
* **rpart**: Explore additional stratification by age and sex using a regression tree. Set **Minimum observations needed to split a node**, then click its **Apply** button; the default is 20. Enable **Include category in the regression tree** to also consider category when multiple categories remain in the filtered data. Sidebar filters still apply; choose **Not selected** in the category filter to include all categories.

If a yellow or red bar appears while verifying target values with *reflimR*, a follow-up analysis with *refineR* is recommended. If the newly estimated limits produce green indicators when re-verified, this suggests that the original target values may be unsuitable. If one or more indicators remain yellow or red, the data may be too challenging for indirect methods; the *mclust* tab can help investigate this further.

zlog values from −1.96 to +1.96 correspond to results within the reference interval used for the transformation. Large absolute zlog values indicate a strong deviation from that interval.

The results panel contains the detailed *reflimR* and *refineR* output. **Download all Reference Intervals** creates a ZIP archive with results for all laboratory parameters, while **Download all zlog values** exports the corresponding values as CSV. 

## Contact

You are welcome to:
- Submit suggestions and bugs at: https://github.com/SandraKla/VeRIf/issues
- Make a pull request on: https://github.com/SandraKla/VeRIf/pulls
- Write an email with any questions and problems to: s.klawitter@ostfalia.de

## Disclaimer

Only anonymized data may be uploaded to this application. This application is provided “as is” and “as available”, without any express or implied warranties of any kind. No warranty is given regarding the accuracy, completeness, reliability, or timeliness of the results. The results are provided for informational and research purposes only and must not be used for diagnosis, treatment, prevention, or any form of clinical or medical decision-making. This application is not a medical device or medical product and does not replace professional medical advice. To the fullest extent permitted by law, the author disclaims all liability for any direct, indirect, incidental, consequential, or special damages arising from the use of this application or its results. Use of this application is entirely at your own risk.


## Publication

Hoffmann, Georg & Trulson, Inga & Adler, Jakob & Klawitter, Sandra & Holdenrieder, Stefan & Klawonn, Frank. (2026). Indirect methods for the verification of reference intervals in laboratory medicine. Critical Reviews in Clinical Laboratory Sciences. 1-17. 10.1080/10408363.2026.2687513. 
