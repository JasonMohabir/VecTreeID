# Genomic equity

**Who gets to decide what a sequence means?** A field scientist who knows a collection site may spot a surprising identification immediately. If the only result returned is a species name in a spreadsheet, that scientist cannot inspect the competing matches or challenge the reference label. Access to the evidence changes who can correct the science.

For VecTreeID, the aim is to put the analysis, its uncertainties and the ability to revise an interpretation in the hands of the scientists responsible for the survey. A regional sequencing service can support that goal if the people asking the questions keep a meaningful role in the decisions.

[Regional partners](#existing-expertise-in-northern-south-america) · [Technology comparison](#what-different-technologies-can-reveal) · [Sustained surveillance](#from-a-survey-to-sustained-surveillance) · [The math of missing results](#when-the-average-hides-a-missing-district)

## Existing expertise in northern South America

[The original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12225702/#men14088-sec-0023) credits scientists across all three countries. For example, Horace Cox and Socrates Herrera helped frame the research. Co-first author Mohini Sooklall contributed to data curation and validation. Maria Eugenia Grillet and Martha Quinones helped curate the data. The paper also acknowledges the field technicians who collected the specimens.

| Country | Partners named in the paper | Wider institutional context |
| --- | --- | --- |
| Guyana | Vector Control Services, Ministry of Public Health | [PAHO's country profile](https://hia.paho.org/en/country-profiles/guyana) describes expanded public laboratory capacity, including genomic sequencing. |
| Colombia | Centro de Investigación Científica Caucaseco and Universidad Nacional de Colombia | [The Instituto Nacional de Salud and PAHO](https://www.paho.org/es/noticias/5-2-2026-opsoms-instituto-nacional-salud-ins-fortalecen-planificacion-conjunta-para) identified integrated surveillance and genomic capacity as joint priorities in 2026. |
| Venezuela | Universidad Central de Venezuela and Centro de Investigaciones de Campo Dr. Francesco Vitanza | [PAHO reported training](https://www.paho.org/es/noticias/7-2-2023-ops-apoya-descentralizacion-diagnostico-epidemiologico-molecular) for 20 molecular laboratory professionals from four states in 2023. The report covers training. It leaves local sequencing availability open. |

Representatives from the three countries also participated in the [2021 agreement on an Amazonian genomic surveillance network](https://otca.org/es-instituida-la-red-subregional-amazonica-de-los-institutos-de-salud-de-los-paises-miembros-para-la-vigilancia-genomica/). These initiatives provide regional context. They do not establish that a given laboratory runs VecTreeID or owns a particular instrument.

## What different technologies can reveal

Consider the same [four invented labels](Amplicon-information.md#three-loci-with-the-same-length). A technology changes which parts of a molecule can be observed and how reliably. A laboratory's ability to sustain that technology is a separate question.

| Technology or service | What the observations can reveal | What a local team needs to know |
| --- | --- | --- |
| [Capillary Sanger sequencing](https://www.thermofisher.com/us/en/home/life-science/sequencing/sanger-sequencing/when-choose-capillary-electrophoresis.html), potentially through a shared facility | A continuous readable stretch can include a site in the middle of a fragment. A short or uncertain trace can still miss it. | For a small collection, can the facility return the underlying traces and explain uncertain calls? What are the transport costs and waiting times? |
| [iSeq 100](https://www.illumina.com/systems/sequencing-platforms/iseq/specifications.html) in the 2 × 150 example | Two windows at the ends resolve all four labels at the end-site locus, and only two pairs at the middle-site locus. | Can the team inspect the evidence from both ends? What part of the timeline is spent waiting for other samples? |
| [MiSeq v2](https://www.illumina.com/systems/sequencing-platforms/miseq/specifications.html) in the 2 × 250 example | The middle of the invented 400-base span becomes visible. Longer actual amplicons can still have a gap. | Are service, trained staff, supplies and scheduled runs reliably available throughout the year? |
| [Portable nanopore sequencing, such as MinION](https://nanoporetech.com/products/sequence/minion) | A continuous read can span the molecule. A full-length read of a shared sequence still leaves the species ambiguous. | Who maintains the computing, assesses uncertainty and supports recurring costs after a grant ends? |

A **fully observed, error-free** 400-base molecule would yield 2, 2 and 1 bits at the middle, end and redundant loci respectively. That row of numbers describes an ideal observation. It makes no platform accuracy claim. [See the mathematical limits](Information-limits.md).

**How to compare options with a limited budget.** Ask each service for a local estimate of the annual cost of staff time, consumables, transport, equipment support and computing. Divide that total by the number of interpretable results returned to the submitting teams within an agreed time. Compare like questions and levels of resolution. A low cost per run can coexist with a high cost per useful result if teams wait months for a batch or receive only a small share of the records.

These are options to evaluate against local evidence. This guide makes no assumption about costs or availability in a particular country. VecTreeID accepts sequence tables or FASTA files for its supported markers. It does not process raw instrument signals or establish that Sanger, nanopore and short-read results are interchangeable.

## From a survey to sustained surveillance

A survey describes the material collected. Surveillance adds repeated observations, interpretation and a way for findings to reach the people responsible for decisions. A barcode survey of mosquitoes can inform that work without measuring whole genomes or establishing disease risk.

Consider an annual report in which the fraction of mosquitoes assigned to species rises. If later reads cover an informative site that earlier reads missed, some of the increase can come from the measurement itself. A reference update or a change in collection locations could have a similar effect. The first question is whether the observations are comparable over time.

| Decision | What locally led surveillance can look like |
| --- | --- |
| Who sets the question? | Field teams and local institutions choose the geographic and taxonomic detail needed for a decision. They agree on what an unresolved result means. |
| Who can check the evidence? | The collecting team receives the results, identifiers, uncertainty and reference versions. A local taxonomist can flag a questionable name and document a correction. |
| Who governs reuse? | Partners agree in advance on stewardship, access to sensitive locations, secondary use, attribution and who can approve sharing. |
| What survives a grant? | Budgets include staff time, training for more than one analyst, maintenance, computing and data stewardship. Institutions keep usable copies of the records. |
| Who receives the result? | Participating teams receive an interpretation in their working language, alongside a record of missing results and an opportunity to respond. |

These are proposed partnership practices. The [WHO network's equity goal](https://www.who.int/initiatives/international-pathogen-surveillance-network) and [UNESCO Recommendation on Open Science](https://www.unesco.org/en/legal-affairs/recommendation-open-science) offer wider context on sustainable capacity, education and stewardship.

## When the average hides a missing district

![Two fictional programs each return 8 of 16 results. One returns 4 to each district. The other returns all 8 to one district and none to the other.](access.png)

Assume the two fictional districts each submit eight specimens. A program can return half the results overall while one district receives none. A pooled percentage cannot tell the local teams which situation occurred.

There is an information-theoretic version of this problem. Let *S* be the true label of a submitted specimen. Let *A* indicate that an interpretable observation reaches the team, with probability *q*. Define *Y* as the returned observation *R* when available, and a distinct missing symbol otherwise. The [chain rule](https://web.stanford.edu/class/ee376a/files/2017-18/lecture_3.pdf#page=5) gives

> **I(S; Y) = I(S; A) + q I(S; R | A = 1).**

The missing symbol reveals availability. If no records return, the contribution from observed sequences is zero. When no result arrives, there is no additional sequence to interpret. If availability is independent of the label, the first term vanishes.

Suppose every returned observation perfectly separates four equally likely labels, both districts have the same label distribution, and access within each district is independent of the label. With independent availability, each returned observation supplies 2 bits. At a 50% return rate both programs average **1 bit per submission**. The first program provides 1 bit per submission in each district. The second provides 2 in one district and 0 in the other.

If missingness depends on the label, *I(S; A)* can be positive. That association could reflect a collection or reporting process. Treating it as molecular evidence would be misleading. This example also begins **after submission**. It cannot measure whose specimens were never collected or accepted.

## What to show beside a national total

- **Representation.** Which sites and periods contributed records? Which intended sites are missing? Record effort where available.
- **Return of results.** For each participating team, show submitted, returned, unresolved and missing counts, plus the time from submission to return.
- **Resolution.** Separate species calls from broader groups. Report independent checks on accuracy where they exist.
- **Local use.** Document who reviewed unexpected assignments, which corrections were accepted and whether the team received the revised interpretation.

In the [study workbook](Biogeography.md), Guyana accounts for 1,793 of 1,988 sample IDs. That imbalance affects pooled summaries. The counts alone cannot measure national biodiversity, laboratory access or equity. The district example above is entirely hypothetical.

[Sampling map](Biogeography.md) · [Species concepts](Species-concepts.md) · [Read a VecTreeID report](Reading-results.md)
