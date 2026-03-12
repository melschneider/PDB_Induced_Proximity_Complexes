# Computationally Tractable Aspects of Molecular Glue Design and Key TPD Resources

## Executive summary

Recent reviews and preprints agree that several components of molecular glue (MG) and broader targeted protein degradation (TPD) design are now computationally tractable: systematic data mining from specialized TPD databases, structural and interface modeling of ternary complexes, degron and neosubstrate prediction, virtual screening and ML-based scoring of MG candidates, and multi-parameter optimization (physicochemical and ADMET). In contrast, fully predictive models of degradation outcomes in cellular context, cooperativity for completely novel ligase–substrate pairs, and resistance mechanisms remain challenging, though emerging workflows (e.g., GlueMap and AF3-type cofolding methods) are beginning to bridge this gap.[^1][^2][^3][^4][^5][^6][^7][^8][^9][^10][^11]

## Conceptual background

Modern TPD primarily uses PROTACs and MG degraders to hijack the ubiquitin–proteasome system by forming ternary complexes between an E3 ligase and a protein of interest (POI), leading to POI ubiquitination and proteasomal degradation. MGs are monovalent, relatively low-MW molecules that typically bind an E3 ligase (for degraders) and create or stabilize a neomorphic protein–protein interaction (PPI) surface with the substrate, giving them more drug-like physicochemical profiles than bifunctional PROTACs but making initial discovery harder. Recent landscape analyses emphasize that rational MG discovery is still in its early days, but there is now enough structural and activity data to begin systematic, computation-informed design rather than purely serendipitous screening.[^12][^13][^14][^15][^16][^17][^10][^1]

## High-level view of computationally tractable components

A 2023 ACS JCIM review on TPD computational methods and a 2025 technical ML review both converge on a shared decomposition of tractable tasks: modeling of ternary complex structure, estimation of complex stability and cooperativity, ligand design and virtual screening, and multi-parameter (e.g., ADMET) optimization. A 2025 Drug Discovery Today review focusing specifically on MGs highlights that structure-based and AI-driven approaches now routinely assist in MG hit discovery and optimization for undruggable targets, even though only a few MGs have reached the clinic so far. Complementary work on MG-induced PPIs and ternary complexes provides curated structural datasets and benchmarks, which underpin many of these computational tasks.[^2][^18][^6][^10][^19][^1]

## Structural and interface modeling of ternary complexes

### Current capabilities

Rui et al. compiled known MG-induced ternary complexes, classified their PPI interface types, and reviewed computational approaches for predicting PPIs, arguing that interface-level understanding is central to rational MG design. Classical structure-guided design papers on degraders likewise formalize ternary complexes as three-body binding equilibria with cooperativity, and show that structural features of the ternary interface are key determinants of selectivity and degradation efficiency.[^20][^21][^19]

Cofolding models related to AlphaFold 3 (AF3), Boltz-1, Chai-1, Protenix, and RoseTTAFold All-Atom have been benchmarked on curated MG ternary datasets (MG-PDB and MGBench), achieving about 50% success in predicting PPI interfaces and roughly 33% success in recovering MG–protein interactions for held-out ternary complexes. New AF3-type enhancement schemes such as FKSFold steer diffusion using interface scoring to improve predictions for particularly challenging ternary complexes, successfully reaching sub-3 Å accuracy in several MG ternary systems that baseline models fail on.[^22][^18][^11]

### What this makes tractable

Given a known or hypothesized ligase–substrate pair and a candidate MG scaffold, one can now often generate plausible ternary complex models using AF3-type or cofolding methods, sometimes further refined by MD-based protocols. Where experimental ternary structures (or close analogs) exist, these models can be used to rationalize SAR, identify key interface residues, and propose structure-based modifications to enhance cooperativity or alter selectivity.[^23][^5][^9][^19][^1][^22]

However, AF3-class models still struggle with large interfaces, domain–domain interactions, and many MG degrader complexes, and a substantial fraction of successes derive from training-data memorization rather than de novo generalization. As a result, complex modeling is currently more reliable for “local exploration” around known systems (e.g., CRBN–GSPT1 or VHL-based glues) than for entirely novel ligase–target combinations with no structural precedents.[^18][^11][^1]

## Thermodynamics, cooperativity, and stability of ternary complexes

### Binding affinity and free-energy calculations

CELMoD-focused work has shown that established structure-based methods (e.g., alchemical free-energy or related stability metrics) applied to MG ternary complexes correlate with relative degradation potency within congeneric series, indicating that ternary complex stability is at least partially predictive for degradation. A 2026 JCIM study on hydrogen bonds across multiple MG systems further supports a reproducible relationship between robustness of PPI hydrogen-bond networks in the ternary complex and overall MG-induced complex stability.[^5][^23]

BioRxiv work on GlueMap combines MD, rigorous free-energy calculations, and ML to model MG-mediated TPD, recovering known degraders and identifying new MGs in both CRBN–GSPT1 and DDB1–CDK12 systems, with strong correlations between computed ternary stability and experimental degradation efficiency in many cases. Complementary JCIM work demonstrates that AlphaFold-Multimer plus docking and MD can reproduce experimental MG ternary structures and reveal dynamic features such as water-mediated interaction networks that could be exploited in design.[^8][^9][^24]

### Cooperativity and its partial tractability

Experimental and theoretical analyses emphasize that intrinsic cooperativity (often parametrized by α) is a defining hallmark that distinguishes MGs from bifunctional degraders, because MGs often have weak binary affinities but derive most stability from ternary-induced interactions. Cooperativity-focused experimental protocols and analytical formalisms show that it is possible to extract intrinsic cooperativity directly from binding data given suitable conditions, which in turn provides a quantitative target for computational optimization.[^25][^26][^21]

Computationally, cooperativity is not yet directly and generally predictable, but simulations that dissect contributions of hydrogen-bond networks, interface burial, and dynamic solvent structures do capture mechanistic aspects that correlate with cooperativity in studied systems. Integrative platforms like GlueMap go further by coupling structural features to supervised models of degradation potency, effectively learning surrogate cooperativity metrics even if they cannot fully capture all contributions (e.g., E2/E3 architecture, polyubiquitin chain positioning).[][^9][^24][^23][^5][^8]

## Degron, neosubstrate, and ligase–target compatibility prediction

### Degron resources and sequence-level prediction

Degrons—short linear motifs recognized by E3 ligases—are central determinants of substrate selection in the ubiquitin–proteasome system, including N-/C-terminal degrons. DEGRONOPEDIA provides a proteome-wide web server that searches for degron motifs, maps nearby ubiquitinatable residues and disordered regions, and uses ML to predict N-/C-terminal stability, enabling systematic exploration of potential degrons in candidate targets.[^27][^28][^29][^30]

MetaDegron introduces a multimodal degron-prediction framework built on protein language models to predict E3-targeted degrons, highlighting how learned sequence representations can identify degron-like motifs beyond simple consensus patterns. These tools do not directly solve MG design but make it computationally tractable to map where and how a POI might naturally (or after engineering) engage specific E3 ligases once helped by an MG.[^28]

### From degrons to neosubstrates for MGs

Reviews on MGs emphasize that discovery of new neosubstrates for known ligases (e.g., CRBN, VHL, DCAF15) is a major future direction and that understanding minimal degron requirements will facilitate AI-assisted data mining and molecular design. High-throughput proteomics studies (e.g., degradable kinome mapping) already provide empirical “degradability” maps under given degrader/ligase conditions, which can serve as labels for ML models predicting target amenability to degradation.[^14][^31][^32][^12]

ML models like PrePROTAC predict degradability for PROTAC contexts using protein language modeling, and similar frameworks are being extended to MG settings in recent ML-in-TPD reviews. Together with degron servers and terminus-stability predictors, this makes it computationally feasible to prioritize POIs with compatible or engineerable degrons for a chosen ligase, long before investing in extensive wet-lab screens.[^31][^29][^2][^28]

## Virtual screening, AI-driven design, and prioritization of MG candidates

### Structure-based and physics-informed virtual screening

Rational-design reviews and case studies highlight that naïve binary docking of a small molecule into an E3 pocket is not sufficient for MG discovery; instead, the MG-induced ternary interface and cooperativity must be considered. GlueMap explicitly demonstrates an integrated pipeline that (i) samples ternary complex ensembles by MD, (ii) computes stability metrics, (iii) uses supervised VAEs and attention-based regressors to relate structural features to degradation potency, and (iv) performs hierarchical virtual screening over billions of compounds, recovering known MGs and yielding multiple new nanomolar degraders.[^33][^21][^24][^19][^8]

Large-scale benchmarking of cofolding models on MG-PDB/MGBench underscores that AF3-type models alone are not yet sufficient for general MG discovery, but are valuable components in multi-step workflows for scoring ternary geometries and interfaces generated by docking or generative models. A 2026 JCIM analysis comparing statistical (ML) and physics-based protocols concludes that AlphaFold-Multimer, docking, MD, and water-network analysis together provide a robust starting point for rational MG optimization, especially when calibrated on existing structural data.[^11][^18][^9]

### Machine learning across the MG/TPD pipeline

The 2025 ML technical review on TPD outlines three main ML use cases already in active development: ternary complex prediction/scoring (including cofolding and graph-based models), degrader design (PROTAC linkers and MG scaffolds) via generative models, and prediction of degradation efficiency or Dmax/DC50 from structural and molecular descriptors. A 2025 Drug Discovery Today MG-specific computational review similarly emphasizes structure-based and AI platforms for MGs, including generative design for undruggable targets and integration with quantum-computing-inspired methods for more accurate energetics.[^10][^2]

Beyond MG-specific tools, general TPD ML models like DeepPROTACs and PrePROTAC show that deep learning on degrader–target–ligase triples can predict degradation capacity with good accuracy, using PROTAC-DB-derived data; conceptually similar architectures are being adapted to MG datasets as MolGlueDB and MGTbind mature. Overall, these advances make it computationally tractable to build task-specific ML models for MG triads, provided sufficient curated ternary and activity data are available.[^3][^34][^6][^31]

## From structural models to degradation outcomes and cellular context

### Partial tractability of degradation prediction

Several reviews stress that while ternary complex formation is necessary for degradation, it is not sufficient: degradation outcomes depend on relative orientation of ubiquitination sites to E2-loaded ubiquitin, residence times, and compatibility with the full Cullin–RING ligase assembly. GlueMap, for example, finds strong but not perfect correlation between computed ternary complex stability and measured degradation efficiency, with notable outliers where dynamics within the large ligase architecture appear limiting.[^13][^21][^24][^1][^8]

Recent MG and TPD overviews also highlight that degradation profiles are influenced by target expression, subcellular localization, cell-type-specific UPS capacity, and feedback pathways, which remain difficult to encode quantitatively in current models. Consequently, computational methods are currently best viewed as tools for ranking and triaging MG candidates rather than fully predicting quantitative degradation curves in cellular systems.[^17][^35][^13]

### Cellular mechanisms, resistance, and safety

Dana-Farber TPD webinars by Danette Daniels and others emphasize dynamic cellular mechanisms such as hook effects, kinetic competition between binding, ubiquitination, and degradation, and resistance mutations in ligase or substrate hotspots, all of which complicate direct mapping from structural models to phenotype. TPD and MG clinical reviews note that off-target degradation and emergent resistance remain major hurdles, and that current computational off-target and safety models are largely adapted from conventional drug discovery rather than built specifically for TPD.[^36][^37][^12][^13]

Nevertheless, large-scale proteomics datasets (e.g., “degradable kinome” maps and unbiased chemoproteomics) combined with MG/PROTAC perturbations offer training data for future ML models that may better capture system-level degradation behavior, although these remain in early stages. For a practicing designer, this means that computational tools are reliable for local structure–activity reasoning and prioritization, but empirical validation is still essential for degradation efficiency, selectivity, and safety.[^35][^32][^31]

## Databases specifically for molecular glues and TPD

### MolGlueDB

MolGlueDB is a dedicated online database of MGs that aggregates chemical structures, physicochemical properties, targets, and activity data for MG degraders and PROTACs exhibiting MG-like behavior. It defines primary and secondary targets based on degradation profiles, records cases where PROTACs appear to act via glue-like mechanisms, and standardizes bioactivity measures (e.g., degradation metrics), making it a central resource for MG-focused data mining and model building.[^4][^3]

For MG design, MolGlueDB enables queries by ligase, target, chemical scaffold, and degradation metrics, and can be used to assemble training sets for ML models or to identify structural motifs and interface patterns associated with successful MGs. Its curated mapping between MGs and ternary interactions also dovetails with newer structural resources like MGTbind, supporting integrated structural–activity analyses.[^6][^3][^4]

### MGTbind: MG ternary interactome

MGTbind is a comprehensive database of MGs and their ternary interactome, containing over 3000 manually curated MGs and nearly 4000 ternary interactions annotated with bioactivities such as degradation capacity, biochemical activity, and cellular effects. It also collects hierarchical binding affinities to enable exploration of cooperativity and integrates ternary complex structural data from both the Protein Data Bank and AF3 predictions, with interactive visualization tools.[^6]

Because MGTbind aligns ternary structures with quantitative bioactivity data, it is particularly suited for developing and validating structure-based or ML models linking interface features to degradation outcomes. For a working computational chemist, it effectively acts as a pre-assembled benchmark and training corpus for ternary complex modeling, interface classification, and cooperativity analysis in the MG space.[^19][^18][^6]

### TPDdb and general TPD registries

TPDdb is a comprehensive targeted protein degradation database that catalogs degraders across modalities (MGs, PROTACs, etc.) with annotations of degrader type, ligase, target, and associated bioactivity. It allows users to start from a TPD type (e.g., MG) and then filter or enumerate all degraders of that class, facilitating cross-modality comparisons and the identification of ligase–target pairs that have already been successfully addressed by MGs or other degraders.[^38][^39]

Together with general TPD registries and literature-mined collections, TPDdb provides a broader context within which MGs can be compared against PROTACs and other degraders for given targets or ligases, aiding decisions about when an MG versus a bifunctional approach may be more promising.[^13][^38][^17]

### PROTAC-DB and related resources

Although PROTAC-focused, PROTAC-DB (now in version 3.0) is highly relevant for MG design because it offers a large, curated dataset of degraders with structures, degradation capacities (DC50, Dmax, percent degradation), binding affinities, cellular activities, and, in updated versions, pharmacokinetic parameters. DeepPROTACs and other ML models trained on PROTAC-DB demonstrate how such databases can support predictive models of degradation capacity, which is directly analogous to what MolGlueDB and MGTbind now enable in the MG domain.[^40][^34][^41][^42][^3][^31][^6]

Database commons entries and associated NAR articles highlight that PROTAC-DB includes thousands of degraders, hundreds of warheads, thousands of linkers, and over a hundred E3 ligands, along with manually curated physicochemical and biological data, making it a rich comparison point for MGs in terms of property distributions and design biases. Cross-analyzing MGs from MolGlueDB/MGTbind with PROTACs from PROTAC-DB can elucidate how MGs differ in 3D shape and ADMET properties relative to bifunctional degraders, informing scaffold selection.[^43][^44][^45][^3][^17][^6]

## Degron and UPS-related resources relevant to MG design

DEGRONOPEDIA is a proteome-wide degron-inspection server that searches sequences for known degron motifs, maps nearby ubiquitination-capable residues and disordered regions, and uses ML to infer N-/C-terminal stability; it is freely accessible at degronopedia.com. Reviews on terminus-focused degrons and E3 ligase recognition provide mechanistic context for interpreting DEGRONOPEDIA outputs and for identifying candidate ligase–substrate pairs where MGs might enhance degron exposure or affinity.[^29][^30][^27][^28]

MetaDegron extends this line of work by integrating protein language models and multimodal features to predict E3-targeted degrons, underscoring how modern sequence models can generalize beyond simple motif scanning. In MG design, these tools can be combined with expression and localization data to prioritize targets that intrinsically harbor ligase-compatible degrons that are accessible or can be made accessible in an MG-stabilized complex.[^2][^28][^29]

## Key reviews and conceptual papers on MG discovery and design

A 2022 Biochemistry review, “Molecular Glues: The Adhesive Connecting Targeted Protein Degradation to the Clinic,” systematically catalogs discovered MGs, their ligases, and targets, and explicitly calls out the need for computational tools (e.g., docking of MG-induced PPIs and AI-guided design) to rationalize interfaces and guide discovery beyond CRBN. A 2022 MDPI review on MGs likewise emphasizes the potential of molecular docking and AI to identify compatible ligase–target pairs and to design new MGs once interface chemistry is understood, while highlighting the importance of defining minimal degron motifs.[^46][^12][^14]

The 2023 RSC Chem Biol review on MG-induced ternary PPIs focuses on structural classification and computational PPI-prediction methods, providing a conceptual bridge between structural biology and computational interface design for MGs. More recent MG-focused computational reviews and opinion pieces (e.g., “Rational Design of Molecular Glues: Breakthroughs and Perspectives” and “Computational approaches enhance the design of molecular glue degraders for undruggable proteins”) synthesize case studies and point toward workflows integrating cofolding, docking, MD, free-energy calculations, ML, and generative design.[^47][^33][^10][^19]

Historical and conceptual analyses of ternary-complex recognition in degraders articulate how cooperation, three-body binding equilibria, and hook effects should be incorporated into computational design thinking, moving beyond binary affinity metrics. These works collectively outline what aspects of MG action are amenable to modeling (e.g., relative ternary stabilities within congeneric series) versus those still largely empirical (e.g., cellular degradation kinetics and resistance evolution).[^21][^20]

## Dana-Farber TPD webinars and YouTube resources

The Dana-Farber Targeted Protein Degradation Webinar Series YouTube channel hosts multiple talks directly relevant to MGs and computational TPD. For example, Jay Bradner’s webinar on molecular glues discusses conceptual criteria for distinguishing MGs from bifunctional degraders, emphasizes non-saturable kinetics, and illustrates intra-molecular glue concepts that broaden thinking beyond classical ternary complexes.[^48][^49][^37][^50][^36]

Danette Daniels’ webinar on dynamic cellular mechanisms of TPD highlights ternary complex formation, hook effects, and differences between PROTACs and MGs, providing valuable mechanistic intuition for interpreting computational predictions and discrepancies. More recent webinars in the series discuss biochemical and cellular assays for characterizing MGs and PROTACs, resistance hotspot mapping via mutagenesis of ligase substrate receptors, and the role of structural biology in guiding degrader design, all of which complement in silico work.[^49][^37][^50][^36]

## Practical computational pipeline for MG design (today)

Given current tools and data, a practical, computation-informed MG design workflow typically starts with selecting an E3 ligase (often CRBN, VHL, or DCAF15) and POI based on biology, then using degron and UPS resources (DEGRONOPEDIA, MetaDegron, degradable-kinome data) to assess intrinsic degradability and potential ligase compatibility. Next, MG and TPD databases (MolGlueDB, MGTbind, TPDdb, PROTAC-DB) can be mined to identify existing MGs, ternary structures, and SAR around similar ligase–target systems or related protein families, informing choice of chemical starting points and interface hypotheses.[^32][^3][^38][^4][^40][^28][^29][^13][^6]

Structural and cofolding tools (AF3-type models, MG-PDB-trained workflows, GlueMap-like MD + ML pipelines) can then be used to build and refine ternary complex models for candidate MG scaffolds, followed by physics-based stability calculations and interface analyses to rank modifications and prioritize synthetic efforts. Throughout, ML models trained on curated MG/TPD datasets (e.g., MolGlueDB, MGTbind, PROTAC-DB-derived DeepPROTAC-like architectures) can score candidates for degradation potential and flag potential off-target profiles, while standard ADMET prediction tools filter for drug-likeness.[^34][^1][^3][^18][^5][^8][^9][^19][^2][^6]

Critically, all these computational steps are most reliable for relative ranking within defined chemical and target neighborhoods rather than absolute prediction for arbitrary ligase–target pairs, so they should be tightly coupled to iterative experimental campaigns (biochemical ternary assays, proteomics-based degrader profiling, resistance mapping) as frequently highlighted in reviews and webinars. Nonetheless, the availability of rich databases and increasingly capable structure- and ML-based methods makes MG design far more computationally tractable today than even a few years ago.[^1][^48][^36][^13]

## Limitations and frontier challenges

Despite rapid progress, major challenges remain: AF3-type models and cofolding approaches show limited accuracy on many MG systems, especially those involving large interfaces or novel ligases, and often rely on training-data memorization. Free-energy and MD-based approaches are computationally expensive and sensitive to model setup, limiting their routine application to large virtual libraries, though workflows like GlueMap demonstrate how to amortize these costs via hierarchical screening and ML surrogates.[^7][^24][^18][^8][^9][^11]

On the biological side, degradation outcomes depend on UPS network context, target abundance and localization, and feedback and resistance mechanisms, all of which are only partially captured in current datasets and models. Off-target degradation and long-term safety liabilities are also under-modeled; current computational safety assessments are mostly inherited from small-molecule inhibitors and do not yet fully reflect the event-driven, catalytic nature of degraders.[^51][^12][^35][^13]

Addressing these gaps will likely require tighter integration of high-throughput perturbation data (e.g., proteome-wide degradation maps under diverse MGs), systems pharmacology modeling, and generative models explicitly trained on MG-specific structure–activity relationships, as argued in several recent reviews and perspective articles. Until then, computational tools should be viewed as powerful but approximate guides for MG design that excel at narrowing search spaces and elucidating mechanisms, rather than as replacements for experimental characterization.[^52][^10][^2]

## Copyable resource links for NotebookLM

Below is a non-exhaustive list of primary resources (papers, databases, and videos) discussed above, formatted as plain links for direct use in tools like NotebookLM.

- Molecular glues clinical and discovery landscape (Biochemistry 2022): https://pmc.ncbi.nlm.nih.gov/articles/PMC9910052/[^14]
- Broad MG review (MDPI 2022): https://www.mdpi.com/1422-0067/23/11/6206[^46]
- TPD computational methods (ACS JCIM 2023): https://pubs.acs.org/doi/10.1021/acs.jcim.3c00603[^1]
- MG-induced ternary PPIs (RSC Chem Biol 2023): https://pubmed.ncbi.nlm.nih.gov/36908699/[^19]
- Ternary complex recognition and cooperativity (Mol Cell Oncol 2017): https://pmc.ncbi.nlm.nih.gov/articles/PMC5869862/[^21]
- In silico MG binding affinity vs degradation (ACS JCIM 2023): https://pubs.acs.org/doi/10.1021/acs.jcim.2c01386[^5]
- H-bond robustness in MG ternary stability (ACS JCIM 2026): https://pubs.acs.org/doi/10.1021/acs.jcim.5c02718[^23]
- Statistical and physics-based MG modeling (JCIM 2025): https://pubmed.ncbi.nlm.nih.gov/40492588/[^9]
- Comparative cofolding benchmarks for MG ternaries (MG-PDB/MGBench): https://colab.ws/articles/10.1101%2F2025.05.25.655997[^11]
- GlueMap MG design platform (bioRxiv 2025): https://www.biorxiv.org/content/10.1101/2025.01.13.632817v2.full[^53]
- MG rational-design perspective (ChemRxiv): https://chemrxiv.org/doi/pdf/10.26434/chemrxiv-2023-50fwj-v2[^33]
- ML in TPD (PROTACs and MGs) review (Drug Discov Today 2025): https://pubmed.ncbi.nlm.nih.gov/41318024/[^2]
- Computational approaches for MG design (Drug Discov Today 2026): https://pubmed.ncbi.nlm.nih.gov/41360220/[^10]
- General TPD and MG clinical advances review (2024): https://pmc.ncbi.nlm.nih.gov/articles/PMC11539257/[^13]
- Targeted protein degradation overview and design principles (MDPI 2023): https://www.mdpi.com/1424-8247/17/1/100[^17]

- MolGlueDB – molecular glue database (NAR 2025 article): https://academic.oup.com/nar/article/54/D1/D1510/8239508[^3]
- MolGlueDB – web interface: https://pmc.ncbi.nlm.nih.gov/articles/PMC12807675/[^4]
- MGTbind – MG ternary interactome database (NAR 2025): https://academic.oup.com/nar/article/54/D1/D1500/8306129[^6]
- TPDdb – comprehensive TPD database (NAR 2026 + site): https://academic.oup.com/nar/article/54/D1/D1683/8285777[^38]
- TPDdb web portal: https://tpddb.idrblab.net[^39]
- PROTAC-DB original NAR article: https://pmc.ncbi.nlm.nih.gov/articles/PMC7778940/[^54]
- PROTAC-DB 2.0 (NAR 2022): https://pmc.ncbi.nlm.nih.gov/articles/PMC9825472/[^44]
- PROTAC-DB 3.0 (NAR 2024): https://pmc.ncbi.nlm.nih.gov/articles/PMC11701630/[^40]
- PROTAC-DB portal: http://cadd.zju.edu.cn/protacdb/[^41]
- PROTAC-DB summary in Database Commons: https://ngdc.cncb.ac.cn/databasecommons/database/id/7313[^45]

- DEGRONOPEDIA – degron inspection server (NAR 2024): https://academic.oup.com/nar/article/52/W1/W221/7639542[^29]
- DEGRONOPEDIA web site: https://degronopedia.com[^27]
- MetaDegron degron-prediction framework (Bioinformatics 2024): https://academic.oup.com/bib/article/25/6/bbae519/7828723[^28]
- Review on E3s recognizing protein termini and degrons (Mol Cell 2022): https://pmc.ncbi.nlm.nih.gov/articles/PMC9098119/[^30]

- DeepPROTACs degradation predictor (2022): https://pmc.ncbi.nlm.nih.gov/articles/PMC9681730/[^34]
- Genome-wide degradability prediction / PrePROTAC (2023): https://pmc.ncbi.nlm.nih.gov/articles/PMC10464998/[^31]

- Dana-Farber TPD webinar channel: https://www.youtube.com/@danafarbertpd
- Jay Bradner – Molecular Glues webinar: https://www.youtube.com/watch?v=eDZ8UHi1EhI[^48]
- Danette Daniels – Dynamic mechanisms of TPD: https://www.youtube.com/watch?v=Cs2Xpej8vGI[^36]
- TPD webinar on MGs and biochemical/cellular assays: https://www.youtube.com/watch?v=_8mbRbYbYdw[^49]
- TPD webinar on conditional/photocaged degraders and resistance hotspots: https://www.youtube.com/watch?v=eAOLiIXWF4w[^37]
- Additional Dana-Farber TPD webinars (playlist example): https://www.youtube.com/live/Hjr-VGzmxTM[^50]

---

## References

1. [Targeted Protein Degradation: Advances, Challenges, and Prospects for Computational Methods](https://pubs.acs.org/doi/10.1021/acs.jcim.3c00603) - ...the development of compounds that are currently in human trials, with some showing promising clin...

2. [Machine learning in targeted protein degradation drug design: a technical review of PROTACs and molecular glues - PubMed](https://pubmed.ncbi.nlm.nih.gov/41318024/) - Targeted protein degradation (TPD) allows catalytic removal of disease-associated proteins by exploi...

3. [MolGlueDB: an online database of molecular glues - Oxford Academic](https://academic.oup.com/nar/article/54/D1/D1510/8239508) - Abstract. Molecular glue degraders (MGDs) and proteolysis-targeting chimeras (PROTACs) are two promi...

4. [MolGlueDB: an online database of molecular glues - PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807675/) - Molecular glue degraders (MGDs) and proteolysis-targeting chimeras (PROTACs) are two prominent appro...

5. [On Ternary Complex Stability in Protein Degradation: In Silico Molecular Glue Binding Affinity Calculations](https://pubs.acs.org/doi/10.1021/acs.jcim.2c01386) - Molecular glues are small molecules that simultaneously bind to two proteins, creating a chemically ...

6. [MGTbind: a comprehensive database of molecular glue ternary interactome](https://academic.oup.com/nar/article/54/D1/D1500/8306129) - Abstract Molecular glues (MGs) are an emerging class of small molecules capable of inducing or enhan...

7. [SE(3)-Equivariant Ternary Complex Prediction Towards Target Protein
  Degradation](https://arxiv.org/abs/2502.18875) - ...PROTACs) and
molecular glue degraders (MGDs) are the primary small molecules that induce
TPD. Bot...

8. [Computational Modeling of Ternary Complex Formation and Targeted Protein Degradation Mediated by Molecular Glues](https://sciety.org/articles/activity/10.1101/2025.01.13.632817) - We introduce GlueMap, a computational toolkit to discover and optimize molecular glues. GlueMap inte...

9. [Accommodating Statistical and Physics-Based Computational Protocols for Molecular Glue Model and Evaluation - PubMed](https://pubmed.ncbi.nlm.nih.gov/40492588/) - Molecular glues (MGs) offer a promising strategy for modulating protein-protein interactions (PPIs) ...

10. [Computational approaches enhance the design of molecular glue ...](https://pubmed.ncbi.nlm.nih.gov/41360220/) - Computational approaches enhance the design of molecular glue degraders for undruggable proteins. Dr...

11. [Comparative assessment of co-folding methods for molecular glue ternary structure prediction](https://colab.ws/articles/10.1101%2F2025.05.25.655997) - ABSTRACTMolecular glues (MGs) represent an emerging therapeutic paradigm capable of inducing or stab...

12. [Molecular Glues: The Adhesive Connecting Targeted Protein Degradation to the Clinic](https://pubs.acs.org/doi/10.1021/acs.biochem.2c00245) - ...and subsequent degradation, new therapies for unmet medical needs are being designed and develope...

13. [Targeted protein degradation: advances in drug discovery and clinical practice](https://pmc.ncbi.nlm.nih.gov/articles/PMC11539257/) - ...TPD not only enhances the efficacy of treatments but also expands the scope of protein degradatio...

14. [Molecular Glues: The Adhesive Connecting Targeted Protein ...](https://pmc.ncbi.nlm.nih.gov/articles/PMC9910052/) - Targeted protein degradation is a rapidly exploding drug discovery strategy that uses small molecule...

15. [[PDF] Targeted protein degradation: from mechanisms to clinic](https://labs.dana-farber.org/ebertlab/sites/g/files/prcqxy371/files/2025-04/tsai_mnrcb_2024.pdf)

16. [Targeted Protein Degradation with PROTACs and ...](https://blog.crownbio.com/targeted-protein-degradation-with-protacs-and-molecular-glues) - MGDs are also catalytic, similar to PROTACs, meaning they can facilitate the degradation of multiple...

17. [From PROTAC to TPD: Advances and Opportunities in Targeted Protein Degradation](https://www.mdpi.com/1424-8247/17/1/100) - PROTAC is a rapidly developing engineering technology for targeted protein degradation using the ubi...

18. [Benchmarking Cofolding Methods for Molecular Glue Ternary Structure Prediction](https://pubs.acs.org/doi/10.1021/acs.jcim.5c01860) - Molecular glues (MGs) represent an emerging therapeutic paradigm capable of inducing or stabilizing ...

19. [Protein-protein interfaces in molecular glue-induced ternary complexes: classification, characterization, and prediction - PubMed](https://pubmed.ncbi.nlm.nih.gov/36908699/) - Molecular glues are a class of small molecules that stabilize the interactions between proteins. Nat...

20. [Structural basis of PROTAC cooperative recognition for selective protein degradation](https://pmc.ncbi.nlm.nih.gov/articles/PMC5392356/) - Inducing macromolecular interactions with small molecules to activate cellular signaling
is a challe...

21. [Molecular recognition of ternary complexes: a new dimension in the structure-guided design of chemical degraders](https://pmc.ncbi.nlm.nih.gov/articles/PMC5869862/) - Molecular glues and bivalent inducers of protein degradation (also known as PROTACs) represent a fas...

22. [FKSFold: Improving AlphaFold3-Type Predictions of Molecular Glue–Induced Ternary Complexes with Feynman–Kac–Steered Diffusion](http://biorxiv.org/lookup/doi/10.1101/2025.05.03.651455) - We introduce an AI model, FKSFold, that uses Feynman–Kac steered diffusion as an inference-time stra...

23. [Understanding the Role of H-Bonds in the Stability of Molecular Glue-Induced Ternary Complexes.](https://pubs.acs.org/doi/10.1021/acs.jcim.5c02718) - Protein-protein interaction (PPI) networks play a central role in many biological processes, and thu...

24. [Discovery of molecular glues by modeling ternary complex ...](https://labs.sciety.org/articles/by?article_doi=10.21203%2Frs.3.rs-8207749%2Fv1) - The rational design of molecular glue degraders is challenging because glue-mediated protein degrada...

25. [Rational Screening for Cooperativity in Small-Molecule Inducers of Protein–Protein Associations](https://pmc.ncbi.nlm.nih.gov/articles/PMC10603787/) - The hallmark of a molecular glue is its ability to induce cooperative protein–protein interactions, ...

26. [Experimental Conditions to Retrieve Intrinsic Cooperativity α Directly from Single Binding Assay Data Exemplified by the Ternary Complex Formation of FKBP12, MAPRE1 and Macrocyclic Molecular Glues](https://www.mdpi.com/1422-0067/26/7/2936) - The incorporation of disease-relevant targets in a compound-dependent manner into ternary complexes ...

27. [About - DEGRONOPEDIA](https://degronopedia.com/degronopedia/about)

28. [MetaDegron: multimodal feature-integrated protein language model ...](https://academic.oup.com/bib/article/25/6/bbae519/7828723) - Here we develop a novel deep-learning framework, namely MetaDegron, for predicting E3 ligase targete...

29. [DEGRONOPEDIA: a web server for proteome-wide inspection of ...](https://academic.oup.com/nar/article/52/W1/W221/7639542) - Abstract. E3 ubiquitin ligases recognize substrates through their short linear motifs termed degrons...

30. [How the ends signal the end: Regulation by E3 ubiquitin ligases ...](https://pmc.ncbi.nlm.nih.gov/articles/PMC9098119/) - Specificity of eukaryotic protein degradation is determined by E3 ubiquitin ligases and their select...

31. [Elucidation of genome-wide understudied proteins targeted by PROTAC-induced degradation using interpretable machine learning](https://pmc.ncbi.nlm.nih.gov/articles/PMC10464998/) - Proteolysis-targeting chimeras (PROTACs) are hetero-bifunctional molecules that induce the degradati...

32. [Mapping the Degradable Kinome Provides a Resource for ...](https://www.sciencedirect.com/science/article/pii/S0092867420314458) - Targeted protein degradation (TPD) refers to the use of small molecules to induce ubiquitin-dependen...

33. [[PDF] Rational Design of Molecular Glues: Breakthroughs and Perspectives](https://chemrxiv.org/doi/pdf/10.26434/chemrxiv-2023-50fwj-v2) - Molecular glues are monovalent molecules that facilitate the recruitment of target proteins for degr...

34. [DeepPROTACs is a deep learning-based targeted degradation predictor for PROTACs](https://pmc.ncbi.nlm.nih.gov/articles/PMC9681730/) - The rational design of PROTACs is difficult due to their obscure structure-activity relationship. Th...

35. [Emerging Concepts of Targeted Protein Degrader Technologies via ...](https://pmc.ncbi.nlm.nih.gov/articles/PMC12193120/) - Targeted protein degradation (TPD) has emerged as a revolutionary strategy for modulating protein fu...

36. [Danette Daniels - Dana-Farber Targeted Degradation Webinar Series](https://www.youtube.com/watch?v=Cs2Xpej8vGI) - Dr. Danette Daniels - Unlocking the dynamic cellular mechanisms of targeted protein degradation. 

A...

37. [Dana-Farber Targeted Degradation Webinar Series - YouTube](https://www.youtube.com/watch?v=eAOLiIXWF4w) - ... Molecular Medicine) - Charting functional ... About Dana-Farber Targeted Protein Degradation Web...

38. [TPDdb: the comprehensive database of targeted protein degrader](https://academic.oup.com/nar/article/54/D1/D1683/8285777) - Alternatively, users can begin with selecting a TPD type (e.g. Molecular Glue, PROTAC) and then filt...

39. [TPDdb: Targeted Protein Degradation Database](https://tpddb.idrblab.net)

40. [PROTAC-DB 3.0: an updated database of PROTACs with extended pharmacokinetic parameters](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701630/) - ... therapeutic technology that leverages the ubiquitin-proteasome system to target protein degradat...

41. [PROTAC-DB](https://cadd.zju.edu.cn/protacdb/about) - Proteolysis-targeting chimeras (PROTACs) which induce targeted protein degradation by the ubiquitin-...

42. [PROTAC-DB: an online database of PROTACs](https://pubmed.ncbi.nlm.nih.gov/33010159/) - Proteolysis-targeting chimeras (PROTACs), which selectively degrade targeted proteins by the ubiquit...

43. [PROTAC-DB 2.0: an updated database of PROTACs](https://academic.oup.com/nar/article/51/D1/D1367/6775390) - Abstract Proteolysis targeting chimeras (PROTACs), which harness the ubiquitin-proteasome system to ...

44. [PROTAC-DB 2.0: an updated database of PROTACs](https://pmc.ncbi.nlm.nih.gov/articles/PMC9825472/) - ...chimeras (PROTACs), which harness the ubiquitin-proteasome system to selectively induce targeted ...

45. [PROTAC-DB - Database Commons](https://ngdc.cncb.ac.cn/databasecommons/database/id/7313)

46. [Molecular Glues: Capable Protein-Binding Small Molecules That Can Change Protein–Protein Interactions and Interactomes for the Potential Treatment of Human Cancer and Neurodegenerative Diseases](https://www.mdpi.com/1422-0067/23/11/6206/pdf?version=1654064090) - ...MG compounds with distinct chemical structures. The high flexibility of MG–protein interaction pr...

47. [Protein-protein interfaces in molecular glue-induced ternary ...](https://pubs.rsc.org/en/content/articlelanding/2023/cb/d2cb00207h) - Protein-protein interfaces in molecular glue-induced ternary complexes: classification, characteriza...

48. [Jay Bradner - Dana-Farber Targeted Degradation Webinar Series](https://www.youtube.com/watch?v=eDZ8UHi1EhI) - Dr. Jay Bradner - Molecular Glues. 

About Dana-Farber Targeted Protein Degradation Webinar Series:
...

49. [Dana-Farber Targeted Degradation Webinar Series - YouTube](https://www.youtube.com/watch?v=_8mbRbYbYdw) - ... molecular glues with ... " #dfci #tpd #crbn About Dana-Farber Targeted Protein Degradation Webin...

50. [Dana-Farber Targeted Protein Degradation Webinar Series - YouTube](https://www.youtube.com/live/Hjr-VGzmxTM) - ... danafarbertargetedproteindegradation.org. Zoran Rankovic - Dana-Farber Targeted Protein Degradat...

51. [Targeted protein degradation for cancer therapy](https://www.nature.com/articles/s41568-025-00817-8)

52. [The science behind the systematic discovery of molecular glues](https://www.drugtargetreview.com/article/187071/the-science-behind-the-systematic-discovery-of-molecular-glues/) - We explore the challenges of molecular glue discovery, the promise of systematically reprogramming E...

53. [[PDF] Discovery of molecular glues by modeling ternary complex ... - bioRxiv](https://www.biorxiv.org/content/10.1101/2025.01.13.632817v2.full.pdf) - The rational design of molecular glue degraders is challenging because glue-mediated protein degrada...

54. [PROTAC-DB: an online database of PROTACs](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778940/) - Abstract Proteolysis-targeting chimeras (PROTACs), which selectively degrade targeted proteins by th...

