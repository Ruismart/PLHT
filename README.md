# PLHT (will update very soon!)

## Description     

A ***P***CA-based ***L***inear ***H***olistic ***T***rajectory method to measure the postnatal development level for mouse intestinal Epithelium/Fibroblast: 

Using mouse intestinal scRNAseq WT data (Epcam+ Epithelial & Pdgfra+ Mesenchymal) and trajectory features merged/filtered from stage-DEGs (P00-P07-P14-P21-P28), we have built a PCA-based linear model to regress A holistical time coordinate along postnatal development, which could be applied to the comparison of maturity level between CTL-vs-CKO, as well within any other normalized singlecell or bulk transcriptome datasets.


## Installation       

You can install the initial version of PLHT like so:

``` r
devtools::install_github("Ruismart/PLHT", subdir="v1.1.0")
```

## Tutorial            

### This is a basic example:

``` r
# load
library(PLHT)

## basic example code
# for bulk RNAseq, input matrix
traj.test  <- plht(mat = log2(mat_pc+1),
                   design = design,
                   stsp = "KO",       # set standard sample condition
                   stsp.type = "median",     # would normalize median of standard to base level
                   scale = TRUE,
                   mat.coef.EpC = mat.coef.EpC,
                   mat.coef.Fib = mat.coef.Fib,
                   features.overlap = T)


# for scRNAseq, input seurat obj
test.seur <- plht.seur(seur.obj = test.seur,
                       assay = "RNA",
                       condition = "condition",
                       stsp = "P0",
                       stsp.type = "median",
                       mat.coef.EpC = mat.coef.EpC,
                       mat.coef.Fib = mat.coef.Fib
                       )
```

### More details see links below: 


#### Report of modeling
  &emsp;&emsp;[**PLHT.modeling**](https://github.com/Ruismart/PLHT/tree/main/tutorial/)       


#### Tutorial using several public datasets           

  &emsp;&emsp;[**local bulk**](https://github.com/Ruismart/PLHT/tree/main/tutorial/) 

  &emsp;&emsp;[**public single**](https://github.com/Ruismart/PLHT/tree/main/tutorial/) 

           
##            

## Update             
### v1.2.0e       
(Experimental Version 202612)             

As the whole process is mixed with Maturation/Proliferation/Differentiation(+Turnover/Shedding for EpC), it would be a complex network dynamics, A linear coordinate to fit the five key time-course snapshots after birth is a quite concise way but might not be a proper model to mimic the actual biological programs.      

#### An abstract representation in a mathematical way would look like this                         

Each cell's observed expression profile is modeled as a noisy, non-linear mixture
of several latent biological factors:               

$$
\Large z_i = (m_i, d_i, p_i, \ell_i)
$$

$$
\Large x_i = F(z_i, b_i) + \varepsilon_i
$$

where:

- $\Large x_i$: the observed expression vector of cell $\Large i$;
- $\Large m_i$: maturation state;
- $\Large d_i$: differentiation state;
- $\Large p_i$: proliferation state;
- $\Large \ell_i$: cell lineage / subtype identity;
- $\Large b_i$: technical factors such as batch and sequencing quality;
- $\Large F$: the unknown mixing process. We do **not** assume it is linear.

PLHT(v1.1.0) as One Readout, could be viewed as a single linear projection of the observed expression:

$$
\Large s_i = w^\top x_i
$$

where $\Large s_i$ is the resulting score and $\Large w$ is the projection vector
(the learned/developed score axis).


After taking the course 'Artificial Intelligence in Life Sciences' (BIO4805 at Westlake instructed by Prof. Jianyang Zeng), I've tried to extend this tool with additional three non-linear models.        

#### Model specifications

| Model | EpC input | Fib input | Scoring architecture |
|---|---|---|---|
| PLHT | PC3, PC5 | PC1, PC2 | Original fixed linear formula |
| MLP | PC3, PC5 | PC1, PC2 | 2 → 16 → 8 → 1 |
| AE | 2,211 features | 2,783 features | Encoder: features → 64 → 32 → 9; maturation head reads all nine latent dimensions |
| Structured_AE | 2,211 features | 2,783 features | Same encoder; maturation head reads latent dimensions 1–3 only |

For both autoencoders, the decoder reconstructs the input during training. It is not required when scoring a new dataset.

The structured AE divides its nine-dimensional latent space into:

- **dimensions 1–3:** maturation;
- **dimensions 4–6:** lineage identity;
- **dimensions 7–9:** proliferation.

Only the maturation partition contributes to `Tc.EpC` or `Tc.Fib`. The lineage and proliferation heads provide auxiliary supervision during training and do not participate in scoring.

  &emsp;&emsp;[**Modeling Details**](https://github.com/Ruismart/PLHT/tree/main/tutorial/)      

#### Usage 
```r
# with one parameter 'model' added, the usage is exactly the same
model = "PLHT"            # original v1.1 linear coordinate; default
model = "MLP"             # multilayer perceptron
model = "AE"              # supervised autoencoder
model = "Structured_AE"   # structured supervised autoencoder
```


## 

--

## How to cite       
                    
Xiaoran Zhao, Shaorui Liu, Ruodi Yang, Huiting Xi, Wenjun Lu, Jiawei Wang, Hui Li, Yinsheng Wang, Heping Xu, Danyang He. A vagal brain-gut axis orchestrates postnatal intestinal maturation through neuro-fibroblast crosstalk. Cell. 2026 Dec 2: S0092-8674(26)01391-7. https://doi.org/10.1016/j.cell.2026.11.009.                 
             
https://github.com/Ruismart/Kdm6b-Brain-Gut             
               









