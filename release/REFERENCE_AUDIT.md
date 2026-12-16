# Manuscript reference audit — 15 December 2026

Scope: all 25 bibliography entries in `preprint/main.tex`, their citation contexts, and the requested third-person prose revision. No numerical routines, code examples, commits or publications were changed by this audit.

## Metadata

All 20 journal-article DOIs were retrieved successfully from the publisher-deposited Crossref records. Authors and their order, titles, journal volumes, and pages or article numbers match the manuscript, with the qualifications below. The remaining DOI is an arXiv DOI, checked against arXiv rather than Crossref. Four entries cite official documentation or source code without DOIs. A Crossref lookup failure for the arXiv DOI is not evidence of an invalid DOI: arXiv registers these through DataCite.

- Maginn: the journal landing page says published 21 December 2018 but assigns the article to volume 1, issue 1 (2019); the downloaded journal PDF also gives 2019. The manuscript retains the issue year. The PDF spells the last author's name **Elliott**; the online record has **Elliot**. The manuscript correctly follows the PDF. The article-title suffix `[Article v1.0]` has been restored.
- McCluskey: online 30 December 2024, print issue 14 January 2025, volume 21(1), 79–87. The manuscript correctly retains 2025.
- Tan/PEMD: first online 12 December 2025, assigned to Digital Discovery 5, 193–202 (2026). The manuscript correctly uses the issue year 2026. The paper's publisher record says Wenke **Ji**, matching the manuscript; a repository README has Jia instead and was not used to override the publisher.

## Source support, entry by entry

The source-access descriptions distinguish full-text checks from abstracts and implementation checks. They do not assert that every final publisher PDF was read.

| Citation key | Metadata | Evidence for the manuscript's use |
| --- | --- | --- |
| Abraham2015 | Crossref; SoftwareX 1–2, 19–25 (2015) | Publisher abstract identifies GROMACS as the simulation software. This citation identifies software; the ethanol README separately identifies the actual preparation settings. |
| Jorgensen1983 | Crossref; JCP 79, 926–935 (1983) | Foundational water-model reference for TIP3P. This audit did not independently rederive the model parameters from the full paper. The example README identifies TIP3P from GROMACS `oplsaa.ff`. |
| Jorgensen1996 | Crossref and ACS issue record; JACS 118, 11225–11236 (1996) | Original OPLS all-atom force-field reference. No claim is made that this paper validates the tutorial's particular ethanol trajectory. Full-text parameter-by-parameter comparison was not performed. |
| MDAnalysis2011 | Crossref and Wiley record; JCC 32, 2319–2327 (2011) | Describes the MDAnalysis library. It predates NoJump, so the NoJump sentence now also cites the current MSD documentation that explicitly describes that transformation. |
| Maginn2019 | Crossref and journal PDF; LiveCoMS 1, 6324, issue year 2019 | Full PDF, Section 5.2.3: excludes ballistic and noisy late regions, recommends stating window selection and variability in D. Supports the introduction. Its explicit half-time recommendation elsewhere concerns VACF integration, not a universal MSD cutoff; the manuscript makes no such attribution. |
| GromacsMSD | Official GROMACS 2026.4 documentation | Separate maximum-lag and origin-spacing controls support the stated distinction. This documentation version is not presented as the version used for preparing the ethanol trajectory. |
| MDAnalysisMSD | Official MDAnalysis 2.11.0 documentation | Windowed all-origin MSD, direct/FFT alternatives and NoJump are documented; EinsteinMSD has no dedicated maximum-lag parameter. Frame selection is not a maximum-lag argument. |
| Bullerjahn2020 | Crossref; JCP 153, 024116 (2020) | Full author preprint checked: correlations between MSD values, GLS and uncertainty analysis support the warning about ordinary regression errors. Final publisher title includes “self-diffusion”; the shorter preprint title was not substituted. |
| McCluskey2025 | Crossref; JCTC 21, 79–87 (2025) | Full arXiv manuscript checked: analytical covariance and Bayesian regression explicitly account for correlations. The latest retrieved manuscript is arXiv v9; it was not represented as the final publisher PDF. |
| PyLAT2019 | Crossref; JCIM 59, 1301–1305 (2019) | Identifies the software. Specific implementation statements are checked against the separately cited official source files. |
| PyLATsource | Official master `src/MSD.py` and `src/calcDiffusivity.py` | MSD.py lines 45–53 reuses the same starts across lags and normalizes by their count; lines 86–96 choose the count/lag extent. calcDiffusivity.py lines 48–85 uses near-unit log–log slopes and a final linear regression. This is not the tutorial's halved-lag algorithm. |
| VonBulow2020 | Crossref; JCP 153, 021101 (2020) | Author preprint abstract explicitly describes erroneous constant-pressure unwrapping caused by fluctuating box sizes. Supports the narrow caution about fluctuating-cell treatment, not a blanket claim that NoJump is invalid. |
| Tang2004 | Crossref and ACS record; JPCB 108, 18204–18213 (2004) | The indexed full-text passage on manuscript page I, following Figure 10/Table 5, explicitly contrasts decreasing origin counts with using the same number in every time region. The current direct PDF download returned an archive wrapper; the passage was rechecked in the indexed primary-paper text. It establishes count conventions, not proof that Tang used every indexing detail of this implementation. |
| Bengtson2014 | Crossref; Computational Materials Science 83, 362–370 (2014) | Available author-manuscript copy, Computational methods, explicitly fixes the number of origins to half the block size. The final publisher PDF was not accessed. The manuscript cites this count only, not the validity of that paper's uncertainty estimates. |
| PymatgenDiffusion | Official `DiffusionAnalyzer` source | `constant` uses the first `avg_nsteps` starts; the windowed mode uses all eligible starts. `as_dict()` stores smoothed, avg_nsteps, time_step, step_skip and other inputs. Supports both mode and serialization statements. |
| Kneller1995 | Crossref; CPC 91, 191–214 (1995) | Publisher abstract states FFT evaluation of correlation functions. de Buyl's full paper independently and explicitly attributes the MSD fast-correlation method to Kneller et al. Final Kneller full text was not accessed. |
| DeBuyl2018 | Crossref and JOSS; 3, 877 (2018) | Full published paper checked: FFT/FCA, MSD evaluation, zero padding and sample-count normalization. Directly supports the FFT precedent. |
| MorganMcCluskey2026 | Crossref and publisher record; Solid State Ionics 444, 117249 (2026) | Final publisher abstract explicitly lists estimator, fitting-window extent and time averaging as determinants of uncertainty. The introduction's one-sentence description is directly supported by that final abstract. Indexed preprint v3 text also supports it. The final full paper was not read. |
| LiNi2023 | Crossref; CPC 284, 108599 (2023) | Authors' MD2D repository explains scanning available time intervals and reporting D versus interval. Supports the narrowly phrased “examination of time intervals”; not an assertion of the same search algorithm. |
| Moustafa2024 | Crossref; JCP 160, 024114 (2024) | Full accepted manuscript checked: binary sampling and automated fitting-domain selection, including GLS. This differs from halving boundaries on an already saved MSD. |
| Tan2026 | Crossref and RSC record; Digital Discovery 5, 193–202 (2026) | Official PEMD `calc_slope_msd()` source checks sliding-window deviations of local log slopes from one. The supplement could not be retrieved in this audit (403/404), and this accessible function does not implement an R² cutoff. The manuscript was narrowed from “slope and linearity criteria” to **“moving-window slope selection”**, which the inspected implementation supports. |
| Amin2026 | Official arXiv v1, 2610.39513 (29 October 2026) | Full HTML methods, Self-diffusivity: logarithmic lags, longest contiguous near-unit-slope run, at least 12 points and a closest-to-unit fallback if none qualifies. Supports the description; explicitly cited as a preprint. |
| Pranami2015 | Crossref and ACS; JCTC 11, 4586–4592 (2015) | Publisher abstract explicitly states violation of linear-regression assumptions and the importance of independent simulations. Full article text was not accessed. The manuscript's general warning is supported; it does not adopt every recommendation as a universal rule. |
| Davison2012 | Crossref/IEEE and author's accepted manuscript; CSE 14(4), 48–56 (2012) | Accepted manuscript describes automated computational-context capture and Sumatra. Supports the provenance precedent. The exact optional example's behavior was tested separately, not established by this citation. |
| Huber2020 | Crossref and full Nature HTML; Scientific Data 7, 300 (2020) | Describes AiiDA workflow automation and data-provenance capture. Supports the general precedent only; no AiiDA integration is claimed. |

## Main evidence links

- [Maginn journal record](https://livecomsjournal.org/index.php/livecoms/article/view/v1i1e6324) and [journal PDF](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)
- [Tang primary-paper copy](https://citeseerx.ist.psu.edu/document?doi=6f480267ddb904f3f4a88c3d5d108f368a661bd8&repid=rep1&type=pdf), page I, paragraph after the diffusion figure discussion
- [Bengtson manuscript copy](https://paperzz.com/doc/7928060/first-principles-molecular-dynamics-modeling-of-the-licl), Computational methods
- [Amin full methods](https://arxiv.org/html/2610.39513v1), Self-diffusivity
- [Morgan/McCluskey final publisher record and abstract](https://www.sciencedirect.com/science/article/pii/S0167273826001256)
- [PyLAT MSD](https://github.com/MaginnGroup/PyLAT/blob/master/src/MSD.py) and [fitting](https://github.com/MaginnGroup/PyLAT/blob/master/src/calcDiffusivity.py)
- [pymatgen source](https://github.com/materialyzeai/pymatgen-analysis-diffusion/blob/main/src/pymatgen/analysis/diffusion/analyzer.py)
- [MD2D author repository](https://github.com/lyg-ucl/md2d)
- [PEMD inspected source](https://github.com/HouGroup/PEMD/blob/main/PEMD/analysis/msd.py)
- [Moustafa accepted manuscript](https://www.cbe.buffalo.edu/apps/people/pdfPub.php?id=5763)
- [de Buyl published paper](https://www.theoj.org/joss-papers/joss.00877/10.21105.joss.00877.pdf)
- [Davison accepted manuscript](https://andrewdavison.info/files/reproducible_research_CiSE.pdf)
- [AiiDA full paper](https://www.nature.com/articles/s41597-020-00638-4)
- [NoJump documentation and algorithm reference](https://docs.mdanalysis.org/2.11.0/documentation_pages/transformations/nojump.html)

## Changes and remaining limits

The bibliography's Maginn title was completed, the NoJump claim received the current documentation citation, and the PEMD description was narrowed to the accessible evidence. No incorrect DOI or mismatched volume/page pair was found. Third-person prose replaces first-person narration and instructions addressed to the reader; all six literal code blocks and every equation remain unchanged.

The audit does not establish novelty, scientific correctness of all cited studies, or proof of diffusion. Final publisher full texts were unavailable for several entries, as identified individually above. Moving-branch source URLs identify the inspected implementation but are not immutable snapshots; pinning them to revisions would improve the durability of future audits.

## Added MDTransport reference and source check — 15 December 2026

The subsequent comparison-table update adds Verma2026 as reference 26. The official ACS record confirms A. K. Verma, A. S. Thorat and J. K. Shah, the MDTransport title, JCIM 66(16), 9989–10003 (2026), DOI 10.1021/acs.jcim.6c00558. The published methods describe automatic slope-based interval selection, optional manual bounds and OLS/WLS/GLS, with warning-and-report behavior when the tolerance fails. This additional metadata was checked against ACS, rather than included in the original 20-record Crossref retrieval.

The origin-mode statement was checked against revision `7979b767b608442892865d2747d5b3e4d98ead94`, `mdtransport/util_msd.py`: `process_msd_fft_array()` constructs positive lags 1..N-1 and counts N-k, and callers divide displacement sums by accumulated counts. It therefore uses all available origins in that FFT path. `util_diffusion.py` checks the best mean slope deviation against 0.075, logs a warning and returns the interval, allowing fitting to continue. The table does not extend this description to every historical release or to non-MSD calculations. Pinned source links are in docs/REFERENCE.md.

## Water GROMACS command and comparison — 16 December 2026

Section 5.1 adds a successfully executed GROMACS 2026.1 command and maps its flags to MSD Origins settings. This runtime version is distinguished from the 2026.4 source review. The local DCD was converted to oxygen-only PDB/TRR with all frames retained; the committed conversion script reproduces those files byte for byte. Both water manual fits give approximately 4.5311e-5 cm²/s. The maximum curve difference, 0.0392%, occurs at the lag cap; a direct loop verifies the smaller origin set caused by floating-point cap filtering in this specific record. Raw XVG, exact command/version, comparison JSON and checker are retained in examples/tip3p_1ns/gromacs_comparison/. No new bibliography entry or numerical-method change was required.
