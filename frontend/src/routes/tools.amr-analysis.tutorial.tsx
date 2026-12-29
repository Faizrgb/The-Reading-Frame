import { createFileRoute } from "@tanstack/react-router";

import { Glossary, ResultExplainer, TutorialList, TutorialProse, TutorialShell } from "@/components/workspace/tutorial";

function AmrTutorial() {
  return (
    <TutorialShell
      tool="/tools/amr-analysis"
      toolTitle="AMR Analysis"
      intro="How multiple resistance resources are queried, how their evidence is normalised and reconciled, what every reported field means, and the distinctions that must never collapse: unavailable is not negative, and genotype is not phenotype."
      sections={[
        {
          id: "what",
          title: "What this tool does",
          body: (
            <TutorialProse>
              <p>
                This workspace submits a nucleotide sequence to several independent antimicrobial-resistance resources, records
                what each one reported, normalises those reports into a common shape, and groups them into reconciled findings that
                describe one determinant at a time. Each resource remains individually inspectable at every stage.
              </p>
              <p>
                The resources are queried through the platform. Which ones are available depends on the deployment, and the resource
                status panel always tells you which took part in a given analysis. Nothing is inferred for a resource that did not
                run.
              </p>
            </TutorialProse>
          ),
        },
        {
          id: "when",
          title: "When to use it",
          body: (
            <TutorialList
              items={[
                "You have an assembled contig or gene sequence and want to know which resistance determinants the resources report in it.",
                "You want to see whether independent resources agree about a determinant, and exactly where they differ.",
                "You need the reference identifiers, identity and coverage behind a resistance call rather than a summary label.",
                "You need a provenance record — tool and database versions, timestamps, input hash — for a result you intend to cite.",
                "You want to inspect the raw output of each resource without leaving the interface.",
              ]}
            />
          ),
        },
        {
          id: "input",
          title: "Input requirements",
          body: (
            <TutorialProse>
              <p>
                Submit a nucleotide sequence, normally as FASTA. The contig identifier labels the sequence inside the analysis and
                appears in the evidence records. You may restrict the analysis to specific resources; leaving all of them unselected
                lets the platform use every resource that is both available and applicable to your input type.
              </p>
              <p>
                Resource applicability depends on input type. A resource that only accepts protein input is marked unsupported for a
                nucleotide submission rather than being reported as finding nothing.
              </p>
            </TutorialProse>
          ),
        },
        {
          id: "steps",
          title: "Step-by-step usage",
          body: (
            <TutorialList
              ordered
              items={[
                "Check the resource status panel before submitting, so you know what evidence is obtainable in this deployment.",
                "Paste the sequence and set a meaningful contig identifier.",
                "Select specific resources only if you have a reason to restrict the analysis.",
                "Press Run AMR analysis. This takes longer than the other tools because several external resources are queried.",
                "Start on Overview: analysis status, how many resources completed, and how many findings were reconciled.",
                "Move to Findings and read the main determinants, one card at a time.",
                "Open Why was this reported on a finding to see the evidence and the concordance logic behind it.",
                "Use Cross-resource evidence and the discrepancy matrix to see where resources disagree.",
                "Turn on Research mode for raw resource output, versions and full provenance.",
              ]}
            />
          ),
        },
        {
          id: "basic",
          title: "Basic results explained",
          body: (
            <div className="space-y-3">
              <ResultExplainer
                name="Analysis status"
                nature="Reported by the platform"
                what="The final status of the run, plus counts of reconciled findings, normalised evidence records and raw observations."
                derived="Assembled by the platform from the outcome of each resource query."
                meaning="Read it before the findings. A partial status means your findings rest on fewer resources than intended."
                notMeaning="A successful status does not mean the analysis was exhaustive — only that the resources which ran, ran cleanly."
              />
              <ResultExplainer
                name="Resource status"
                nature="Reported by the platform"
                what="Each resource with its role, state, supported input types, engine version and database version."
                derived="Reported by the platform for the deployment and for this specific analysis."
                meaning="Available and completed resources contributed. Unavailable, misconfigured, failed, timed-out and unsupported resources did not."
                notMeaning="An unavailable resource is not a negative result. It contributes no evidence in either direction, and treating its silence as absence of resistance is a serious error."
              />
              <ResultExplainer
                name="Reconciled finding"
                nature="Reconciled across resources"
                what="One biological determinant, assembled from every normalised evidence record that describes it, with a concordance state."
                derived="The platform groups normalised records that refer to the same determinant and reports the reconciled resistance information together with the identifiers of the records it used."
                meaning="This is the level to read first: what was found, how consistently, and on how much evidence."
                notMeaning="A reconciled finding is a genotypic observation. It is not a susceptibility result, not a clinical interpretation, and not a treatment recommendation."
              />
              <ResultExplainer
                name="Concordance"
                nature="Deterministic reconciliation state"
                what="High, moderate or low concordance, or conflicting evidence."
                derived="Determined by the platform from how the contributing normalised records relate to each other — not by a statistical model and not by a score you can tune."
                meaning="High concordance means independent resources described the determinant consistently. Conflicting evidence means they did not, and the disagreement is shown rather than resolved away."
                notMeaning="Concordance is not a confidence percentage, not a probability that resistance is present, and not a measure of clinical relevance."
              />
            </div>
          ),
        },
        {
          id: "advanced",
          title: "Advanced results explained",
          body: (
            <div className="space-y-3">
              <ResultExplainer
                name="Normalised source evidence"
                nature="Per-resource, normalised"
                what="One record per resource per observation, in a common shape: detection, resistance, mutation, context and provenance."
                derived="Mapped by the platform from that resource's raw output into shared fields. No values are merged between resources at this stage."
                meaning="This is where you check whether each resource genuinely supports a finding, and with what numbers."
                notMeaning="Normalisation does not make resources equivalent. Their databases, thresholds and nomenclature differ, and identical field names can mean slightly different things."
              />
              <ResultExplainer
                name="Detection fields — gene, family, allele, reference identifier"
                nature="Reported by the resource"
                what="What the resource matched: the gene name it uses, the family it assigns, the specific allele and the reference record identifier."
                derived="Taken from the resource's own output and database."
                meaning="Use the reference identifier to look the match up in that resource. Nomenclature differences between resources are expected, and are exactly what the cross-resource view exists to show."
                notMeaning="A gene name is not a phenotype, and two resources using different names do not necessarily disagree."
              />
              <ResultExplainer
                name="Identity, coverage, alignment length, mismatches, gaps, score, E-value"
                nature="Alignment statistics reported by the resource"
                what="How well your sequence matched the resource's reference sequence."
                derived="Computed by that resource's own aligner against its own reference set, with its own thresholds."
                meaning="Read identity and coverage together. High identity over partial coverage can indicate a fragment, a truncation or a shared domain rather than an intact determinant."
                notMeaning="These statistics describe sequence similarity. They are not evidence of expression, not proof of homology, and not a measure of resistance strength. Scores and E-values from different resources are not comparable."
              />
              <ResultExplainer
                name="Resistance fields — mechanism, class, compound, ontology identifiers"
                nature="Annotation reported by the resource"
                what="The mechanism of resistance, the antimicrobial classes and compounds associated with the determinant, and ontology references."
                derived="Retrieved from the resource's curated annotation for the matched reference, not inferred from your sequence."
                meaning="Use it to understand what the determinant is known to do, according to that resource's curation."
                notMeaning="An associated compound is not a prediction that this isolate is resistant to that compound. The annotation describes the reference determinant, not your sample's phenotype."
              />
              <ResultExplainer
                name="Mutation findings"
                nature="Reported by resources that call mutations"
                what="Point changes at a target, given as reference residue, position, alternate residue and a notation."
                derived="Called by resources that compare your sequence to a reference at defined positions. Only resources with that capability contribute here."
                meaning="Relevant where resistance arises from specific substitutions rather than acquired genes. Read the target alongside the notation."
                notMeaning="An absent mutation section does not mean no mutations exist — it commonly means no resource capable of calling them took part in the analysis."
              />
              <ResultExplainer
                name="Genomic context and structural mapping"
                nature="Reported by the platform where available"
                what="Locus information for a finding, and any structural association the platform attaches to it."
                derived="Present only when the backend supplies it for that finding."
                meaning="Useful for locating a determinant in the submitted assembly or relating it to a protein structure."
                notMeaning="Absence of context is not evidence that the determinant is isolated or unplaced; these fields are frequently simply not populated."
              />
              <ResultExplainer
                name="Discrepancy matrix"
                nature="Derived presentation of reported evidence"
                what="A grid of resources against determinants showing which resource reported which determinant."
                derived="Assembled in the interface purely from the normalised evidence the platform returned, with no additional inference."
                meaning="The fastest way to see agreement and disagreement. Read a blank cell alongside that resource's state."
                notMeaning="A blank cell means that resource did not report this determinant. If the resource was unavailable or unsupported, the blank carries no biological meaning at all."
              />
              <ResultExplainer
                name="Raw observations"
                nature="Unmodified resource output"
                what="Exactly what each resource returned, before normalisation."
                derived="Stored by the platform as received."
                meaning="The audit trail. Use it when you need to verify a normalised field or report an anomaly."
                notMeaning="Raw output is not more authoritative than the normalised record — it is the same evidence, unprocessed."
              />
              <ResultExplainer
                name="Provenance"
                nature="Reported by the platform"
                what="Analysis identifier, input hash, start and end timestamps, final status, engine versions and database versions per resource."
                derived="Recorded by the platform during the run."
                meaning="Required for reproducibility. Database versions in particular determine which determinants could have been found at all."
                notMeaning="Matching provenance does not guarantee identical results at a later date if the external resources have changed."
              />
              <TutorialProse>
                <p className="text-foreground">Integration note</p>
                <p>
                  Lineage assignment, mechanism-pathway interpretation and novel-variant investigation are not fields the current
                  AMR endpoint returns. The interface shows what the platform provides — including the interpretation object when it
                  is populated — and does not fabricate the rest.
                </p>
              </TutorialProse>
            </div>
          ),
        },
        {
          id: "why",
          title: "Why was this finding reported?",
          body: (
            <TutorialProse>
              <p>
                Each finding card has a Why was this reported action. It explains the reconciliation deterministically, using only
                the evidence the platform returned: which resources contributed a record, what each one matched, what identity and
                coverage each reported, which resources are silent and in what state, and which concordance state followed.
              </p>
              <p>
                The explanation is descriptive, not probabilistic. It never says a finding is likely or unlikely to be true. It tells
                you what was observed, by whom, and how consistently — and leaves the scientific judgement to you.
              </p>
            </TutorialProse>
          ),
        },
        {
          id: "interpretation",
          title: "Interpretation guidance",
          body: (
            <TutorialList
              items={[
                "Read resource status before findings, every time. Findings are only as broad as the resources that ran.",
                "Unavailable, failed, timed-out and unsupported all mean no evidence — never a negative result.",
                "Absence of a hit is not proof of biological absence. Databases are incomplete, divergent alleles are missed, and assemblies are fragmentary.",
                "A genotypic determinant is not a phenotype. Only laboratory susceptibility testing establishes clinical resistance.",
                "Treat conflicting evidence as information, not as a defect to be resolved by preferring your favourite resource.",
                "Check coverage before accepting a determinant as intact; partial coverage may reflect a fragment on a contig edge.",
                "Record the analysis identifier, input hash and database versions with any result you report.",
              ]}
            />
          ),
        },
        {
          id: "limitations",
          title: "Limitations",
          body: (
            <TutorialList
              items={[
                "Findings depend entirely on the reference databases the resources carry, at the versions deployed.",
                "Resistance annotation describes reference determinants, not the behaviour of your isolate.",
                "Expression, regulation, copy number and epistasis are not assessed.",
                "Assembly quality limits detection; determinants split across contigs may be reported partially or not at all.",
                "Resource statistics are not comparable across resources, and no combined statistical confidence is calculated.",
                "The analysis is a genotypic screen of a submitted sequence. It is not diagnostic and must not be used to guide treatment.",
              ]}
            />
          ),
        },
        {
          id: "workflow",
          title: "Example workflow",
          body: (
            <TutorialList
              ordered
              items={[
                "Open the workspace and read which resources are available in this deployment.",
                "Submit an assembled contig with a clear contig identifier, leaving resource selection open.",
                "On Overview, confirm the final status and note any unavailable or failed resources.",
                "On Findings, read each determinant card and its concordance state.",
                "Open Why was this reported on the finding that matters most to you.",
                "Check the discrepancy matrix to see which resources were silent, and cross-check their state.",
                "Enable Research mode to capture versions, provenance and raw output for your records.",
                "If a determinant has a protein association you want to examine structurally, characterize that protein in the Protein Analysis workspace.",
              ]}
            />
          ),
        },
        {
          id: "glossary",
          title: "Glossary",
          body: (
            <Glossary
              terms={[
                ["Determinant", "A genetic element — an acquired gene or a specific mutation — associated with resistance."],
                ["Raw observation", "A resource's output exactly as returned, before normalisation."],
                ["Normalised evidence", "A single resource's observation mapped into the platform's common field structure."],
                ["Reconciled finding", "One determinant assembled from all normalised records describing it, with a concordance state."],
                ["Concordance", "A deterministic state describing how consistently the contributing records agree."],
                ["Conflicting evidence", "Contributing records that disagree. Shown, not resolved."],
                ["Resource state", "Whether a resource was available, completed, partial, unavailable, misconfigured, failed, timed out, rate limited or unsupported."],
                ["Unsupported", "The resource cannot accept the input type submitted, so it was not applicable."],
                ["Unavailable", "The resource could not be reached or is not configured. It provides no evidence either way."],
                ["Identity", "The percentage of matched positions between your sequence and the resource's reference."],
                ["Coverage", "How much of the reference the match spans."],
                ["E-value", "The resource's own expectation statistic for its alignment. Not comparable between resources."],
                ["Mechanism", "How the determinant is curated to confer resistance, for example efflux or enzymatic inactivation."],
                ["Ontology identifier", "A stable reference into a controlled vocabulary used by the resource."],
                ["Genotype", "What the sequence contains."],
                ["Phenotype", "How an organism actually behaves when tested. Not established by this analysis."],
              ]}
            />
          ),
        },
      ]}
    />
  );
}

export const Route = createFileRoute("/tools/amr-analysis/tutorial")({
  head: () => ({ meta: [
    { title: "AMR Analysis Tutorial — The Reading Frame" },
    { name: "description", content: "How resistance resources are queried, normalised and reconciled, what every evidence field means, and why unavailable is never negative." },
    { property: "og:title", content: "AMR Analysis Tutorial — The Reading Frame" },
    { property: "og:description", content: "Multi-resource resistance evidence, concordance and provenance explained." },
    { property: "og:type", content: "article" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: AmrTutorial,
});
