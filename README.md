# Behavioural and Neuroanatomical Correlates of Recovery from Eating Disorders

![R](https://img.shields.io/badge/Language-R-276DC3?logo=r)
![Research](https://img.shields.io/badge/Research-Eating%20Disorders%20%26%20Neuroimaging-teal)

This repository contains the analysis scripts accompanying our manuscript investigating behavioural and neuroanatomical characteristics associated with recovery from anorexia nervosa (AN) and bulimia nervosa (BN).

**Manuscript status:** Under review at *Translational Psychiatry*.

## Study Overview

Recovery from eating disorders is a multidimensional process involving changes in eating behaviours, psychological functioning, physical health and brain structure. However, the extent to which these characteristics differ between individuals with current eating disorders, individuals following recovery and healthy controls remains incompletely understood.

Using clinical, behavioural and structural neuroimaging data, this study investigates characteristics associated with eating disorder recovery and those that may persist following recovery.

The analytical framework integrates:

- Multidimensional behavioural and psychiatric phenotyping.
- Assessment of personality traits, mental health, substance use, well-being and everyday functioning.
- Comparisons between current eating disorder groups, recovered groups and healthy controls.
- Regional cortical thickness and subcortical volume measures.
- Sparse canonical correlation analysis (sCCA) to identify multivariate brain–behaviour associations.
- Cross-validation and permutation-based statistical evaluation.
- Sensitivity analyses accounting for BMI and global cortical thickness.

## Study Groups

| Abbreviation | Description |
|---|---|
| AN | Anorexia nervosa |
| recAN | Recovered anorexia nervosa |
| BN | Bulimia nervosa |
| recBN | Recovered bulimia nervosa |
| HC | Healthy controls |

The study evaluates behavioural and neuroanatomical differences associated with current illness and recovery status, including characteristics that may persist following clinical recovery.

## Analytical Framework

```mermaid
flowchart TD
    A[Clinical and neuroimaging data] --> B[Clinical groups]
    A --> C[Behavioural phenotyping]
    A --> D[Structural neuroimaging]

    B --> E[AN and recAN comparisons]
    B --> F[BN and recBN comparisons]

    C --> G[Personality traits]
    C --> H[Eating behaviours and mental health]
    C --> I[Psychiatric comorbidity]
    C --> J[Substance use]
    C --> K[Well-being and functioning]

    D --> L[Cortical thickness]
    D --> M[Subcortical volumes]

    E --> N[Group-level behavioural comparisons]
    F --> N
    C --> N

    C --> O[Sparse canonical correlation analysis]
    L --> O
    M --> O

    O --> P[Recovery-related model]
    O --> Q[Persistence-related model]

    P --> R[Cross-validation and permutation testing]
    Q --> R

    R --> S[Sensitivity analyses]
    S --> T[BMI adjustment]
    S --> U[Global cortical thickness adjustment]
```

## Repository Contents

### 1. Behavioural and Clinical Phenotyping

| Script | Description |
|---|---|
| [personality-full.R](personality-full.R) | Group comparisons across personality traits and related psychological characteristics. |
| [mental health-full.R](mental%20health-full.R) | Analysis of eating behaviours, mental health symptoms and internalising and externalising problems. |
| [mini-full.R](mini-full.R) | Analysis of psychiatric measures derived from the Mini-International Neuropsychiatric Interview (MINI). |
| [substance use-full.R](substance%20use-full.R) | Group comparisons of substance use characteristics. |
| [well-being and function-full.R](well-being%20and%20function-full.R) | Analysis of well-being, physical health and everyday functioning. |

The behavioural analysis scripts perform covariate-adjusted group comparisons across multiple phenotypic domains, with correction for multiple testing.

### 2. Multivariate Brain–Behaviour Associations

| Script | Description |
|---|---|
| [primary_scca.R](primary_scca.R) | Primary sparse canonical correlation analyses of recovery-related and persistence-related brain–behaviour associations. |

The sCCA framework investigates multivariate associations between behavioural characteristics and structural brain measures.

Two complementary models are considered:

- **Recovery-related model:** brain–behaviour associations within individuals with current AN and recovered AN.
- **Persistence-related model:** brain–behaviour associations within healthy controls and individuals with recovered AN.

The analytical pipeline incorporates:

- Feature screening within outer training samples.
- Covariate adjustment and feature preprocessing.
- Sparse canonical correlation analysis.
- Inner cross-validation for penalty selection.
- Evaluation of out-of-sample canonical correlations.
- Permutation-based statistical inference using fixed canonical scores.

### 3. Sensitivity Analyses

| Script | Description |
|---|---|
| [bmi_sensitivity.R](bmi_sensitivity.R) | Evaluation of brain–behaviour associations after excluding BMI from behavioural candidate features and adjusting neuroimaging measures for BMI. |
| [global_ct_sensitivity.R](global_ct_sensitivity.R) | Evaluation of brain–behaviour associations after accounting for global mean cortical thickness. |

These analyses examine whether multivariate brain–behaviour associations are robust to variation in BMI and global cortical morphology.

The scripts also evaluate group differences in fixed primary brain scores under alternative covariate adjustment strategies.

### 4. Statistical Visualisation

| Script | Description |
|---|---|
| [AN_plot.R](AN_plot.R) | Visualisation of behavioural group differences among AN, recAN and HC. |
| [BN_plot.R](BN_plot.R) | Visualisation of behavioural group differences among BN, recBN and HC. |
| [plot_permutation_distributions.R](plot_permutation_distributions.R) | Visualisation of permutation distributions and cross-validated canonical correlations. |
