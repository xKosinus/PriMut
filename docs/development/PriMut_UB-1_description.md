# PriMut: Open-Source Desktop Application for Combinatorial Mutagenesis Project Organization

## Abstract

Machine learning-guided protein engineering relies on the systematic exploration of large combinatorial variant libraries, placing considerable logistical demands on both planning and execution of site-directed mutagenesis campaigns. Numerous tools exist to assist in or automate primer design but offer limited support for the organizational complexity inherent to large-scale projects.

Here we present **PriMut**, an open-source, Python-based desktop application designed to organize the workflow of combinatorial mutagenesis projects. The software automates primer design for combinatorial variant libraries while accounting for interference from proximal mutations that lead to overlapping primer binding regions. To minimize experimental effort, a greedy search algorithm identifies shared intermediate constructs across the target library, reducing the total number of required mutagenesis reactions. Experimental protocols are automatically generated, provided as PDF documents displaying a step-by-step mutagenesis protocol. A local variant databank enables variants to be stored and reused across mutagenesis projects, supporting the iterative nature of machine learning-guided engineering campaigns. The application features a graphical user interface built with PySide6 (Qt 6), a cross-platform desktop toolkit for Windows, macOS, and Linux, making the tool accessible to researchers without programming experience.

PriMut is freely available at <https://github.com/xKosinus/PriMut>.

---

## Introduction

Site-directed mutagenesis (SDM) is a common method for introducing specific point mutations into a gene of interest. Since its beginning in 1978, the technique has undergone substantial development — from oligonucleotide-based methods on single-stranded phage templates [1], through DpnI digestion of template DNA [2], to PCR-based approaches using high-fidelity polymerases [3,4] — becoming an indispensable tool across biochemistry, structural biology, and protein engineering.

Primer design is a critical step in site-directed mutagenesis. Planning mutagenesis projects — e.g. design of primers, order of mutations and documentation — is tedious, error-prone, and time-consuming when done manually — especially when multiple mutations have to be introduced into large combinatorial variant libraries. The challenge cumulates when variants are built sequentially, since each new construct depends on an existing one as its template. Without systematic tracking, researchers risk redundant experiments — unknowingly re-synthesizing variants that already may exist in the lab.

Several software tools have been developed to automate mutagenic primer design.

- **SDM-Assist** creates SDM-primers and adds or removes restriction sites through silent mutations to allow efficient identification of mutated clones [5].
- **HTP-OligoDesigner** was an online primer-design tool for high-throughput, sequence-independent gene cloning and SDM [6].
- **Golden Mutagenesis**, provided as a software library and web application, was developed to automate primer design for Golden Gate cloning and graphically evaluate randomization success based on sequencing results [7].
- **Mutation Maker** is an open source oligo design platform designed to optimize primers for single-site saturation mutagenesis, multisite-directed mutagenesis and overlapping oligos for gene assembly [8].

However, none of these tools address the broader planning workflow of a multi-variant mutagenesis project. They design primers for an individual task but provide no guidance on build order, no mechanism for reusing existing variants as templates, and no tracking of which constructs have already been generated. As library sizes grow — especially demanded in machine learning-guided directed evolution [9] — the value of reusing existing constructs becomes increasingly significant.

To address this, we have developed an open-source, Python-based desktop application which we dubbed **PriMut**, featuring an intuitive graphical user interface. Based on a given DNA template and list of target mutations, PriMut automatically designs mutagenic primers and determines a build order that minimises the total number of reactions by identifying shared mutations across variants. Existing constructs are stored in a local database and reused as starting templates for future mutagenesis tasks wherever possible, to prevent redundant experiments. Each construct is assigned a unique, user-defined identifier, providing an unambiguous reference across the protocol and variant database. Furthermore, we provide an alternative colony-based mutagenesis protocol that can save one full working day.

---

## Results

Previously, we reported on the application of protein language models (pLMs) and machine learning to the transaminase variant 3FCR-4M. For this purpose, a training dataset comprising more than 100 characterized single-mutation variants derived from 53 NNK libraries was generated. Our project partner Bio-Prodict, responsible for the machine learning training part, conducted four independent prediction rounds, each yielding 24 variants containing four or five mutations, which were prepared by SDM. The design of the partially overlapping primers and documentation were done manually at that time. In our experience, this preparation was not only time-consuming but also prone to errors and especially demanding in regard of documentation and organization, particularly when considering how to coordinate a sequential build order across variants sharing the same mutations and combinations thereof. This motivated us to develop a generalised solution for such tasks.

### Feature – User Input

PriMut expects three inputs: a DNA template sequence, a list of target variants notated in single-letter mutation (e.g. N123G), and a user-defined label which will be used to generate unique identifier for each construct.

Regarding the template, the stop codon is considered part of the sequence and flanking regions — of exactly 30 bp — upstream and downstream of the coding sequence have to be included. The software checks whether the sequence length is a multiple of three, confirms the presence of a start codon and a stop codon at the expected positions, and verifies that each specified mutation matches the wildtype residue encoded at that position. The user will also be asked whether the first codon of the coding sequence is correct.

For convenience, template sequences can be stored inside PriMut and re-called or deleted anytime. If target variants are provided in a FASTA file as a protein sequence, mutations can be automatically extracted. Sequences from the FASTA file are aligned in a pairwise comparison to the selected template based on the Needleman–Wunsch algorithm [10].

On default, PriMut generates a protocol using one primer pair at a time, but the user can also specify that two primer pairs will be used per reaction.

> **New:** Codon specification by user.

### Feature – Primer Design

The automated primer design is based on our experience from when we manually designed over 150 partially overlapping primer pairs [11]. Several articles highlighted the improvement of primer design based on the QuickChange protocol with 3′-end extensions to overcome primer dimerization and low amplification efficiency [12–15] while maintaining the advantage of intracellular circularization via the homologous sites.

PriMut designs forward and reverse primer pairs for each mutation or group of mutations. Mutations located within 21 nucleotides of each other are first merged into a single primer to minimise the total number of primers required. If a merged group would introduce more than six nucleotide changes, it is split into two primers to avoid compromising primer performance.

For each group, an overlap sequence of up to 15 nucleotides is selected by a multi-criteria scoring algorithm that simultaneously:

- maximises the number of mutations included within the overlap,
- ensures adequate flanking sequence on both sides (minimum 4 nt, hard cutoff 2 nt),
- penalises mutations falling outside the overlap region, and
- minimises deviation from a target melting temperature of 68 °C.

If the 15 nt overlap cannot satisfy the flank constraints, the algorithm allows extensions of up to two additional nucleotides before falling back to a centred overlap. The reverse primer is constructed as the reverse complement of the overlap.

Forward and reverse extensions are then added iteratively, one base at a time, until both primers reach the target melting temperature (Tm) with a difference of no more than 3 °C, with a maximum primer length of 45 nt and a minimum of 30 nt.

When a variant requires multiple sequential primer sets, each subsequent primer is designed on the already-mutated sequence from the previous step rather than the wildtype, ensuring that no reverse mutation occurs throughout multi-step builds. Melting temperatures are calculated using the nearest-neighbour method via the [Primer3]…

> **Note:** The original text at this point of the source file is cut off mid-sentence.

### Feature – Build Order Optimisation

A key feature of PriMut is its ability to determine an efficient sequential build order across a set of target variants. Given a list of multi-mutation variants, the software identifies shared mutations and intermediate constructs that can serve as templates for multiple downstream variants. Thereby, the total number of mutagenesis reactions required is reduced compared to generating each variant independently from the wildtype (Fig. 1).

Variants already present in the local database are automatically detected and excluded from the planning, or offered as starting templates where applicable, further reducing redundant work. When no existing variant in the database is a suitable starting point, the wildtype sequence serves as the default template.

The resulting mutagenesis protocol is provided as a PDF file listing the targeted variants, a step-by-step protocol and all variants that will be produced in numerical order.

![Figure 1](figure1.png)

**Figure 1.** Comparison of classic and optimised multi-variant mutagenesis workflows. *Left:* In the classic approach, each variant is generated independently from the wildtype, resulting in redundant mutagenesis paths and a total number of reactions equal to the number of variants multiplied by the number of mutations per variant. *Right:* In the PriMut-optimised workflow, shared intermediate constructs are identified across target variants and reused as templates, reducing the total number of reactions required. Each circle represents a distinct variant. Steps correspond to sequential mutagenesis rounds that can be performed in parallel within each round.

### Feature – Variant Database

All constructs generated by PriMut are stored in a local JSON-based variant database. Each entry records a unique construct identifier and its mutations relative to the wildtype.

At the start of a new mutagenesis project, PriMut queries the database to identify existing variants matching the new targets — either as final variants, eliminating the need for re-synthesis, or as suitable intermediate templates potentially reducing the number of steps required.

The database can be browsed directly within the GUI to search for specific mutations or a certain number of mutations, and individual entries can be edited or deleted if needed. This allows previously generated variants to be reused across multiple rounds of mutagenesis and helps to avoid unnecessary duplicate work.

### Feature – Documentation and Organization

PriMut generates several output files during the workflow.

- **Main output:** a print-ready PDF protocol organised by round. For each mutagenesis step it lists the parent template, the mutations being introduced and the resulting construct identifier. The protocol can be used directly at the bench to guide through the individual mutagenesis steps.
- **Label sheet:** a separate label sheet PDF can be generated based on selected variants from the database in Herma 10900 format, containing adhesive labels pre-filled with the construct identifier.
- **Primer export:** Primer sequences, including melting temperatures, GC content, and length, are exported as CSV and JSON files and can also be copied directly from the GUI.

All output files are saved to a user-defined directory specified at the start of the session.

### Example Workflow

To demonstrate the utility of PriMut, a set of 10 randomly chosen positions were used to create a combinatorial library consisting of 20 variants, each harbouring four mutations (SI Table 1). A simple sequential workflow would require 80 mutagenesis reactions, excluding mutations in close proximity that can be covered by one primer pair.

By identifying shared mutations across variants and optimal intermediate constructs, PriMut efficiently reduces the number of steps necessary to introduce the mutations, requiring only 46 variants in total. Following the PDF document (Ref to SI), the protocol is organized into sequential rounds: in the first step, four variants are prepared starting from the wildtype; in the second step, eight variants are constructed using the first-round intermediates as templates and continues this hierarchical order to the fourth round.

PriMut designed ten primer pairs covering single site mutations and two additional primer pairs each covering two mutations in close proximity (SI Table 2), reflecting the tool's ability to merge neighbouring mutations into a single primer.

All 46 constructs are automatically stored in the variant database upon running the workflow, meaning that any future campaign targeting overlapping mutations would immediately benefit from the existing intermediates while avoiding redundant mutagenesis reactions.

### Colony-based Mutagenesis Reaction

A traditional site-directed mutagenesis workflow begins with the introduction of the first mutation using the gene of interest as a DNA template. Following whole-plasmid amplification, DpnI digestion is performed to remove the parental template, and an aliquot of the reaction is used for transformation into competent cells. Transformed clones can be selected the following day to inoculate overnight cultures, from which plasmids are isolated on the third day for subsequent mutagenesis reactions. Consequently, the sequential introduction of mutations is inherently limited by the time associated with bacterial growth and plasmid preparation — typically one additional day per mutation.

To circumvent this bottleneck, we explored the use of bacterial colonies directly as template for whole-plasmid amplification, replacing the plasmid isolation step entirely. Colony-PCR is a well-established, analytical technique routinely used to verify the presence of an insert or deletion, where a colony is transferred directly into the PCR reaction rather than using purified plasmid. Although colony-PCR is known to suffer from occasional polymerase inhibition due to cell debris or residual agar, our preliminary experiments using Q5 polymerase showed no visible difference in amplification efficiency compared to purified plasmid template. In rare cases, purified plasmid performed slightly better, which we attribute to the specific primer pair rather than the template quality.

By eliminating the overnight culture and plasmid isolation steps, this colony-based approach effectively reduces the time required per mutagenesis round by one full working day, while also reducing the risk of sample mix-ups that can occur when handling additional tubes and culture vessels across multiple processing steps.

![Figure 2](figure2.png)

**Figure 2.** Comparison of mutagenesis workflows. *Left:* In the common approach, transformed clones are used to inoculate an overnight culture for plasmid isolation on the following day, thereby delaying the mutagenesis project. *Right:* Colonies can be used directly for a mutagenesis reaction as in the analytical colony-PCR, avoiding the preparation of overnight cultures and plasmid isolation during the sequential introduction of mutations.

---

## Conclusion

We developed an open-source, Python-based desktop application that addresses a practical but neglected need in protein engineering: the systematic planning and documentation of multi-variant site-directed mutagenesis campaigns. By integrating automated primer design, build order optimisation, and variant tracking into a single application, PriMut reduces the manual effort, organisational complexity, and risk of error associated with traditional approaches.

For a 20-variant combinatorial library, PriMut reduced the number of required reactions from 80 to 46. Although this example represents a moderate campaign size, the reduction in experimental workload is likely to become more substantial for larger libraries, and might prove useful particularly in the context of machine learning-guided directed evolution. The optional colony-based protocol can further shorten a mutagenesis round by one working day, thereby increasing the throughput of such projects.

As protein engineering projects often involve larger numbers of variants and increasingly complex experimental designs, planning and coordinating laboratory workflows can become a significant practical challenge. PriMut addresses this part of the workflow between computational design and experimental execution by providing a structured environment for planning, tracking, and documenting mutagenesis campaigns.

The software is freely available and can be used without programming experience, making systematic management accessible to a wider group of researchers. We expect PriMut to be particularly useful for researchers carrying out multi-variant mutagenesis experiments in protein engineering and biocatalysis.

---

## References

1. Hutchison, C. A. et al. Mutagenesis at a specific position in a DNA sequence. *Journal of Biological Chemistry* 253, 6551–6560 (1978).
2. Weiner, M. P. et al. Site-directed mutagenesis of double-stranded DNA by the polymerase chain reaction. *Gene* 151, 119–123 (1994).
3. Lundberg, K. S. et al. High-fidelity amplification using a thermostable DNA polymerase isolated from *Pyrococcus furiosus*. *Gene* 108, 1–6 (1991).
4. Ishino, S. & Ishino, Y. DNA polymerases as useful reagents for biotechnology - the history of developmental research in the field. *Front. Microbiol.* 5, (2014).
5. Karnik, A., Karnik, R. & Grefen, C. SDM-Assist software to design site-directed mutagenesis primers introducing "silent" restriction sites. *BMC Bioinformatics* 14, 105 (2013).
6. Camilo, C. M., Lima, G. M. A., Maluf, F. V., Guido, R. V. C. & Polikarpov, I. HTP-OligoDesigner: An Online Primer Design Tool for High-Throughput Gene Cloning and Site-Directed Mutagenesis. *Journal of Computational Biology* 23, 27–29 (2016).
7. Püllmann, P. et al. Golden Mutagenesis: An efficient multi-site-saturation mutagenesis approach by Golden Gate cloning with automated primer design. *Sci Rep* 9, 10932 (2019).
8. Hiraga, K. et al. Mutation Maker, An Open Source Oligo Design Platformfor Protein Engineering. *ACS Synthetic Biology* 10, 357–370 (2021).
9. Yu, T., Boob, A. G., Singh, N., Su, Y. & Zhao, H. In vitro continuous protein evolution empowered by machine learning and automation. *Cell Systems* 14, 633–644 (2023).
10. Needleman, S. B. & Wunsch, C. D. A general method applicable to the search for similarities in the amino acid sequence of two proteins. *Journal of Molecular Biology* 48, 443–453 (1970).
11. G. Weigmann, K. F. et al. Navigating the Sequence-Function Landscape: AI-Driven Discovery of Unseen and Synergistic Mutations in an Amine Transaminase. *ACS Catal.* 15, 15121–15131 (2025).
12. Zheng, L. An efficient one-step site-directed and site-saturation mutagenesis protocol. *Nucleic Acids Research* 32, e115–e115 (2004).
13. Liu, H. & Naismith, J. H. An efficient one-step site-directed deletion, insertion, single and multiple-site plasmid mutagenesis protocol. *BMC Biotechnol* 8, 91 (2008).
14. Qi, D. & Scholthof, K.-B. G. A one-step PCR-based method for rapid and efficient site-directed fragment deletion, insertion, and substitution mutagenesis. *Journal of Virological Methods* 149, 85–90 (2008).
15. Xia, Y., Chu, W., Qi, Q. & Xun, L. New insights into the QuikChange™ process guide the use of Phusion DNA polymerase for site-directed mutagenesis. *Nucleic Acids Research* 43, e12–e12 (2015).
16. Koressaar, T. & Remm, M. Enhancements and modifications of primer design program Primer3. *Bioinformatics* 23, 1289–1291 (2007).

---

## Supporting Information

### Table 1. Example set of combinatorial variants

| No. | Mutations |
|-----|-----------|
| 1   | P18A, L58A, V63I, I146V |
| 2   | P18A, L58A, V63I, C383S |
| 3   | P18A, L58A, S120T, W131F |
| 4   | P18A, L58A, W131F, V385L |
| 5   | P18A, V63I, S120T, A333G |
| 6   | P18A, V63I, S120T, C383S |
| 7   | P18A, V63I, W131F, V385L |
| 8   | P18A, Q77E, A333G, C383S |
| 9   | P18A, S120T, W131F, I146V |
| 10  | P18A, S120T, C383S, V385L |
| 11  | P18A, I146V, A333G, C383S |
| 12  | L58A, V63I, Q77E, W131F |
| 13  | L58A, V63I, I146V, C383S |
| 14  | L58A, V63I, C383S, V385L |
| 15  | V63I, W131F, I146V, V385L |
| 16  | V63I, W131F, A333G, C383S |
| 17  | S120T, W131F, I146V, C383S |
| 18  | S120T, I146V, A333G, V385L |
| 19  | W131F, I146V, A333G, C383S |
| 20  | I146V, A333G, C383S, V385L |

### Table 2. Primers for site-directed mutagenesis generated by PriMut

| Primer Name        | Primer Sequence                          |
|--------------------|------------------------------------------|
| P18A_for           | TCCACGCTTCAACGCACCTGGCGCAACATG          |
| P18A_rev           | GCGTTGAAGCGTGGAAGAAGTTATCACGGTCCC       |
| L58A_V63I_for      | TCGCGGGCGCTTGGTGCGTTAATATTGGCT          |
| L58A_V63I_rev      | ACCAAGCGCCCGCGAAAGCATCCAGCAGTT          |
| I146V_for          | GAAAATTGTTAGTCGTTGGCGCGGTTTTCATGG       |
| I146V_rev          | CGACTAACAATTTTCTTTTTCTCCGGGCGGC         |
| C383S_for          | GTCTGCTGTCTGCGGTGGAATTTGTTAAAGATCGTGACA |
| C383S_rev          | CCGCAGACAGCAGACCTTCGCCACGGACAT          |
| L58A_for           | TCGCGGGCGCTTGGTGCGTTAATGTCGGCT          |
| L58A_rev           | ACCAAGCGCCCGCGAAAGCATCCAGCAGTT          |
| S120T_for          | GGGCGGTACTGACGCAAACGAAACCAATGT          |
| S120T_rev          | GCGTCAGTACCGCCCAGACCAAAGTAAACT          |
| W131F_for          | AACTGATCTTTTATTACAACAATATTCTGGGCCGCCC   |
| W131F_rev          | AATAAAAGATCAGTTTGACATTGGTTTCGTTTGCGTCG  |
| V385L_for          | TGTGCGCGTTAGAATTTGTTAAAGATCGTGACAGCC    |
| V385L_rev          | ATTCTAACGCGCACAGCAGACCTTCGCCAC          |
| V63I_for           | GCGTTAATATTGGCTACGGTCGTCAGGAAATTGCC     |
| V63I_rev           | AGCCAATATTAACGCACCACAGGCCCGCGA          |
| A333G_for          | TGGTGGTGCTGCAGGTGTTGCAAATCTGAAACTGC     |
| A333G_rev          | CCTGCAGCACCACCAATCGGGTGTGCGCTA          |
| Q77E_for           | CGCTGATGAAGCGCGCGAACTGGCCTATTA          |
| Q77E_rev           | CGCGCTTCATCAGCGATTGCTTCGGCAATT          |
| C383S_V385L_for    | GCTGTCTGCGTTAGAATTTGTTAAAGATCGTGACAGCC  |
| C383S_V385L_rev    | ATTCTAACGCAGACAGCAGACCTTCGCCACGG        |
