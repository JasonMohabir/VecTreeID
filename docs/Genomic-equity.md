# Genomic equity

**Imagine getting a spreadsheet that says only *Culex quinquefasciatus*.** You know the collection site. You want to check whether another species could fit. What would you need?

In [the study](Mosquitoes.md#read-figure-6a-from-right-to-left), a reference for that species matched the sample perfectly. The tree showed that several other branches also fit. With both pieces of evidence, you can explain why the authors reported the broader *Culex pipiens* complex.

That is one reason **genomic equity** matters. Scientists who collect and interpret the data need the resources and authority to set the questions, check the evidence, correct a result and decide how others may use it. A team can do that with a local instrument or through a regional service that returns the evidence.

[Regional partners](#existing-expertise-in-northern-south-america) · [Technology comparison](#what-different-technologies-can-reveal) · [Sustained surveillance](#from-a-survey-to-sustained-surveillance) · [The math of missing results](#when-the-average-hides-a-missing-district)

## Existing expertise in northern South America

[The original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12225702/#men14088-sec-0023) credits scientists across all three countries. For example, Horace Cox and Socrates Herrera helped frame the research. Co-first author Mohini Sooklall contributed to data curation and validation. Maria Eugenia Grillet and Martha Quinones helped curate the data. The paper also acknowledges the field technicians who collected the specimens.

| Country | Partners named in the paper | Wider institutional context |
| --- | --- | --- |
| Guyana | Vector Control Services, Ministry of Public Health | [PAHO's country profile](https://hia.paho.org/en/country-profiles/guyana) describes expanded public laboratory capacity, including genomic sequencing. |
| Colombia | Centro de Investigación Científica Caucaseco and Universidad Nacional de Colombia | [The Instituto Nacional de Salud and PAHO](https://www.paho.org/es/noticias/5-2-2026-opsoms-instituto-nacional-salud-ins-fortalecen-planificacion-conjunta-para) identified integrated surveillance and genomic capacity as joint priorities in 2026. |
| Venezuela | Universidad Central de Venezuela and Centro de Investigaciones de Campo Dr. Francesco Vitanza | [PAHO reported training](https://www.paho.org/es/noticias/7-2-2023-ops-apoya-descentralizacion-diagnostico-epidemiologico-molecular) for 20 molecular laboratory professionals from four states in 2023. The report does not specify which sequencing instruments were available. |

Representatives from the three countries also participated in the [2021 agreement on an Amazonian genomic surveillance network](https://otca.org/es-instituida-la-red-subregional-amazonica-de-los-institutos-de-salud-de-los-paises-miembros-para-la-vigilancia-genomica/). These sources document regional collaboration. They leave open which laboratories use VecTreeID or own specific instruments.

## What different technologies can reveal

**What would each option let us see?** Return to the [invented 400-base fragment](Amplicon-information.md#three-loci-with-the-same-length). Site 80 narrows four possible labels to two. Site 200 distinguishes the remaining pair. The question for this example is whether we can read both sites reliably.

| Option | What happens at site 200? | What a local team might ask |
| --- | --- | --- |
| [iSeq 100](https://www.illumina.com/systems/sequencing-platforms/iseq/specifications.html), 2 × 150 | The left read ends at 150 and the right covers 251–400. The site falls in the gap. | Can we inspect both reads? How long do we wait for a batch? |
| [MiSeq v2](https://www.illumina.com/systems/sequencing-platforms/miseq/specifications.html), 2 × 250 | Both reads cover site 200. The pair separates all four labels in the example. | Can we count on trained staff, maintenance and supplies throughout the year? |
| [Capillary Sanger sequencing](https://www.thermofisher.com/us/en/home/life-science/sequencing/sanger-sequencing/when-choose-capillary-electrophoresis.html) through a shared facility | One continuous stretch may include both sites. The signal at each position must be clear enough to interpret. | Can the facility send the original signal trace for review? How long does transport take? |
| [Portable nanopore sequencing, such as MinION](https://nanoporetech.com/products/sequence/minion) | A read that spans the fragment includes both sites. How reliably we can tell the letters apart still matters. | Who supports the computing, reviews uncertain results and pays recurring costs? |

Now change one assumption. Suppose site 200 repeats the distinction at site 80. Even a perfect read of the entire fragment leaves two pairs tied. That is the [limit imposed by this locus](Information-limits.md#an-exact-limit-from-indistinguishable-labels).

These comparisons illustrate coverage. They give no ranking of instrument accuracy, cost or availability. VecTreeID takes sequence tables or FASTA files for COX1 or ITS2. It cannot interpret raw instrument signals. The examples do not establish that different platforms give equivalent results.

### What does a usable result cost?

Agree first on what the team needs to learn and when it needs an answer. For services that meet the same standard, compare

> **Cost per timely result = annual program cost ÷ number of usable results returned on time that year.**

Include staff time, supplies, transport, equipment support and computing. A low price per run can still mean a high cost per useful answer if few results reach the team in time. If none arrive on time, report that directly. The ratio is undefined.

## From a survey to sustained surveillance

A **survey** describes what researchers found in a particular collection. **Surveillance** means returning to a question over time, checking whether observations are comparable and sharing the interpretation with the people who can act on it. Mosquito barcodes can contribute to that effort. They cover a small part of a genome and cannot establish disease risk on their own.

Suppose a higher proportion of mosquitoes receive species names this year. Did the mosquito community change? Perhaps this year’s reads include a site that last year’s reads missed. A new reference sequence or a change in collection sites could also explain the difference. Local teams who know which changes occurred can help sort out these explanations.

| Decision | One way to share responsibility |
| --- | --- |
| Who sets the question? | Field teams and local institutions decide whether a species name is needed or a broader group will answer the question. |
| Who checks the evidence? | The collecting team receives identifiers, competing matches, uncertainty and reference versions. A local taxonomist can document a correction. |
| Who governs reuse? | Partners agree on access to sensitive locations, credit for contributions and who can approve further use. |
| What continues after a grant ends? | Institutions retain usable records and budget for staff time, training, maintenance and computing. |
| Who receives the findings? | Each team receives an interpretation in its working language, a record of missing results and a chance to respond. |

These are proposals for collaboration. The [WHO network’s equity goal](https://www.who.int/initiatives/international-pathogen-surveillance-network) and [UNESCO Recommendation on Open Science](https://www.unesco.org/en/legal-affairs/recommendation-open-science) offer wider context.

## When the average hides a missing district

Two fictional districts each submit eight specimens. Two programs each return eight results in total. Look down the **District B** column. Which program gives that team evidence it can use?

![Both programs return 8 of 16 results. The first returns 4 to each district. The second returns all 8 to District A and none to District B.](access.png)

Both programs return **50% overall**. District B receives four results in the first program and zero in the second. The overall percentage hides that difference.

### How much information reaches each team?

Suppose both districts have the same four equally likely labels. Each returned observation identifies one label perfectly, so it supplies [two bits](Amplicon-information.md#measuring-information-in-bits). Within each district, assume that which results come back is independent of the true label.

In the first program, District B receives four results worth two bits each. That gives **4 × 2 ÷ 8 = 1 bit per submission**. In the second program it receives none.

| Average bits per submission | District A | District B | Both districts combined |
| --- | ---: | ---: | ---: |
| Four results returned to each district | 1 | 1 | **1** |
| All eight results returned to A | 2 | 0 | **1** |

Even the average information per submission hides the difference in access. The calculation starts after submission. It says nothing about people or places left out of the collection entirely.

<details>
<summary>What if some labels are more likely to be missing?</summary>

Let <i>S</i> be the true label. Write <i>A = 1</i> if a usable result reaches the team and <i>A = 0</i> otherwise. Let <i>q</i> be the probability of return. What the team sees, <i>Y</i>, is either the observation <i>R</i> or a distinct “missing” entry.

The team can always tell whether the result arrived. The [chain rule](https://web.stanford.edu/class/ee376a/files/2017-18/lecture_3.pdf#page=5) separates what that fact tells us from what a returned observation tells us.

> **I(S; Y) = I(S; A) + q I(S; R | A = 1).**

- **I(S; A)** measures what we learn about the label from whether a result arrived. In our example this is zero.
- **I(S; R | A = 1)** measures what a returned observation tells us about the label on average. We multiply by the return probability <i>q</i> to express the contribution per submission.

If some labels go missing more often, the first term can be positive. The pattern could reflect how results were collected or reported. It would be misleading to count it as evidence from DNA. If no results ever return, all entries are identical and the information is zero.

</details>

## What to show beside a national total

- **Representation.** Which sites and periods contributed records? Where is information missing?
- **Return of results.** How many submissions did each team make? How many results came back, and how long did they take?
- **Resolution.** Of the returned results, how many named a species, identified a broader group or remained unresolved? Which had independent checks?
- **Local use.** Who reviewed unexpected assignments? Did the team receive any corrections?

In the [study workbook](Biogeography.md), Guyana accounts for 1,793 of 1,988 sample IDs. Those counts describe the collection. They cannot establish differences in national biodiversity, laboratory access or equity. The two districts above are fictional.

[Sampling map](Biogeography.md) · [Species concepts](Species-concepts.md) · [Read a VecTreeID report](Reading-results.md)
