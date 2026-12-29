import { createFileRoute } from "@tanstack/react-router";

import { Glossary, ResultExplainer, TutorialList, TutorialProse, TutorialShell } from "@/components/workspace/tutorial";

function ProteinTutorial() {
  return (
    <TutorialShell
      tool="/tools/protein-analysis"
      toolTitle="Protein Analysis"
      intro="Every physicochemical value this workspace reports, how it is calculated, how far it can be read — and how to interpret the structural evidence tiers without overstating them."
      sections={[
        {
          id: "what",
          title: "What this tool does",
          body: (
            <TutorialProse>
              <p>
                This workspace characterizes a single protein sequence. It calculates physicochemical properties from the amino
                acid composition and order, reports the empirical secondary-structure propensity of the sequence, plots a
                windowed hydropathy profile, and can search structural resources for structures related to the same sequence.
              </p>
              <p>
                Every property here is computed from the sequence with published scales and formulas. None of it is measured, and
                none of it is a machine-learning prediction. The structural section is different in kind: it reports records held
                by external resources, each tagged with the tier of evidence it represents.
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
                "You have a protein sequence, or an ORF translation, and want its basic biochemical description.",
                "You need molecular weight or extinction coefficient for planning a quantification.",
                "You want to know whether the sequence is predominantly hydrophilic or hydrophobic, and where along its length.",
                "You want to know whether any experimental structure exists for a sequence like yours before committing to modelling.",
                "You want to distinguish an experimentally determined structure from a computational model for the same protein.",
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
                Submit an amino acid sequence as raw text or FASTA, or load a file. You may add a label, which is stored with the
                analysis and shown in the results. The hydropathy window sets the number of residues averaged at each position;
                smaller windows are noisier, larger windows are smoother and blur short features.
              </p>
              <p>
                A sequence arriving from the Translation workspace keeps its ORF identifier, so the analysis records where it came
                from. Nothing is forwarded unless you choose the Characterize action there.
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
                "Paste the protein sequence, or press Load example.",
                "Optionally add a label so the result is identifiable later.",
                "Set the hydropathy window — 9 residues is a common default, 19 or 21 suits membrane-spanning searches.",
                "Press Analyze protein.",
                "Read the property grid, then the propensity, hydropathy and composition sections.",
                "Optionally search structural evidence, adding a UniProt accession if you have one.",
                "Open Provenance for identifiers and, in the structural section, read the disclaimers the resources supply.",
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
                name="Validation and length"
                nature="Reported by the platform"
                what="Whether the sequence was accepted, any warnings, and the number of residues."
                derived="Characters are checked against the accepted amino acid alphabet; length is counted after cleaning."
                meaning="Read warnings before the numbers. Non-standard or ambiguous residues affect several calculated properties."
                notMeaning="Acceptance is not a statement that the sequence is a real or complete protein."
              />
              <ResultExplainer
                name="Molecular weight"
                nature="Calculated"
                what="The average molecular mass of the unmodified polypeptide."
                derived="Sum of the average residue masses plus one water molecule, using standard atomic weights."
                meaning="Compare it with an observed mass to check you have the sequence you think you have."
                notMeaning="It excludes post-translational modifications, signal peptide cleavage, bound cofactors, isotope distribution and oligomeric state, so it is not the mass of the mature native protein."
              />
              <ResultExplainer
                name="Theoretical pI"
                nature="Calculated estimate"
                what="The pH at which the calculated net charge of the sequence is zero."
                derived="Computed from the ionisable side chains and termini using published pKa values, iterating the charge equation to the neutral point."
                meaning="A useful starting point for choosing buffer pH or an ion-exchange strategy."
                notMeaning="It is not a measured isoelectric point. Local structural environment, modifications and folding shift real pKa values, and observed pI often differs."
              />
              <ResultExplainer
                name="Charge at pH 7"
                nature="Calculated estimate"
                what="The net charge of the sequence at neutral pH."
                derived="Sum of the fractional charges of ionisable groups at pH 7 from the same pKa set used for pI."
                meaning="Indicates whether the sequence is broadly acidic or basic at physiological pH."
                notMeaning="It is not a measured charge and says nothing about surface charge distribution, which requires structure."
              />
              <ResultExplainer
                name="Instability index"
                nature="Empirical index"
                what="A score derived from the occurrence of specific dipeptides, with a class label attached by the platform."
                derived="Computed with the published dipeptide instability weights (the Guruprasad–Reddy–Pandit approach) and summed over the sequence."
                meaning="Read the class as a coarse, empirically derived expectation about in vitro stability. Treat the boundary as soft."
                notMeaning="It is not a measured half-life, not a thermal stability value, and not a prediction of behaviour in a cell."
              />
              <ResultExplainer
                name="GRAVY"
                nature="Calculated"
                what="Grand average of hydropathy — the mean hydropathy value over the whole sequence."
                derived="Average of the per-residue Kyte–Doolittle hydropathy values."
                meaning="Positive values indicate an overall hydrophobic sequence, negative values an overall hydrophilic one."
                notMeaning="A single average hides local structure. It does not identify transmembrane segments — read the hydropathy profile for that."
              />
              <ResultExplainer
                name="Aliphatic index"
                nature="Empirical index"
                what="A score based on the relative volume occupied by aliphatic side chains."
                derived="Computed from the mole fractions of alanine, valine, isoleucine and leucine with the published coefficients."
                meaning="Higher values have been associated empirically with greater thermostability in globular proteins."
                notMeaning="It is not a melting temperature and not a measurement of thermostability."
              />
              <ResultExplainer
                name="Aromaticity"
                nature="Calculated"
                what="The relative frequency of the aromatic residues phenylalanine, tryptophan and tyrosine."
                derived="Count of those residues divided by sequence length."
                meaning="Relevant to absorbance behaviour and to packing considerations."
                notMeaning="It does not locate aromatic clusters or binding sites."
              />
              <ResultExplainer
                name="Extinction coefficient (reduced and oxidized)"
                nature="Calculated estimate"
                what="The molar absorptivity at 280 nm, given as two values: all cysteines reduced, and cystines formed."
                derived="Sum of the published contributions of tryptophan, tyrosine and cystine residues."
                meaning="Use it with the Beer–Lambert relation to convert an absorbance reading into a concentration. Choose the value matching your redox conditions."
                notMeaning="It is an estimate for the folded-state-independent contributions; sequences without tryptophan or tyrosine give unreliable A280 quantification."
              />
              <ResultExplainer
                name="Amino acid composition"
                nature="Calculated"
                what="Counts and percentages of each residue type."
                derived="Direct counts over the cleaned sequence."
                meaning="Useful for spotting compositional bias — low-complexity regions, charge-rich stretches, cysteine content relevant to disulfides."
                notMeaning="Composition alone does not assign family, function or localisation."
              />
              <ResultExplainer
                name="Secondary-structure propensity"
                nature="Empirical propensity — not a structure prediction"
                what="The fraction of residues whose side chains have a published tendency to occur in helix, sheet or coil conformations."
                derived="Residue-level Chou–Fasman propensity values, tabulated from structures in the literature, summed and expressed as fractions."
                meaning="Read it as a compositional tendency: this sequence is made of residues that often appear in helices, or in sheets. The platform attaches its own note, which you should read."
                notMeaning="It is emphatically not a secondary-structure prediction, not a per-residue assignment, and not comparable to DSSP assignment from a solved structure or to a modern predictor. It cannot tell you where a helix begins or ends."
              />
              <ResultExplainer
                name="Hydropathy profile"
                nature="Calculated"
                what="A windowed average of per-residue hydropathy along the sequence."
                derived="Kyte–Doolittle values averaged over a sliding window of the size you chose, plotted at each position."
                meaning="Sustained strongly positive stretches of roughly 19–21 residues are the classic signature worth investigating as candidate membrane-spanning segments."
                notMeaning="A hydrophobic peak is not a transmembrane helix, not a signal peptide and not a binding site. Confirming any of those needs a dedicated method."
              />
            </div>
          ),
        },
        {
          id: "advanced",
          title: "Advanced results explained",
          body: (
            <div className="space-y-3">
              <TutorialProse>
                <p>
                  Advanced use of this workspace is mostly about reading the same values more carefully: changing the hydropathy
                  window to separate short hydrophobic patches from sustained segments, comparing property sets between related
                  sequences, and checking composition against the propensity figures rather than reading either alone.
                </p>
                <p className="text-foreground">Integration note</p>
                <p>
                  A charge-versus-pH curve, hydrophobic moment, multiple alternative hydropathy scales, hydropathy segment calls,
                  grouped biochemical composition, sequence-complexity measures, built-in pairwise comparison and batch submission
                  are not exposed by the current protein endpoint. The interface deliberately omits them rather than computing
                  substitutes in the browser, because a value calculated here would not carry the platform's verified method or its
                  provenance. Charge at pH 7 is reported, and the profile can be re-run at different windows, which covers part of
                  the same ground.
                </p>
              </TutorialProse>
            </div>
          ),
        },
        {
          id: "structure",
          title: "Structural evidence tiers",
          body: (
            <>
              <TutorialProse>
                <p>
                  Structure is part of protein analysis here, not a separate tool. A structural search returns records from
                  external resources, and every record carries the tier of evidence it represents. The tier is the most important
                  thing on the screen: it determines what the structure can be used for.
                </p>
              </TutorialProse>
              <div className="space-y-3">
                <ResultExplainer
                  name="Tier 1 — Experimental structure"
                  nature="Experimental evidence"
                  what="A structure determined experimentally and deposited in a structural repository, with a method and, for diffraction data, a resolution."
                  derived="Retrieved from the resource; the platform reports the resource's own metadata."
                  meaning="The strongest structural evidence available. Read the method, the resolution and the chain, and check the coverage of your sequence."
                  notMeaning="A deposited structure is one experimental state of one construct. It may lack regions, contain crystallisation artefacts, or differ from your sequence — check identity and coverage before transferring conclusions."
                />
                <ResultExplainer
                  name="Tier 2 — Computational prediction (AlphaFold)"
                  nature="Computational prediction"
                  what="A predicted model from a structure-prediction resource, with the resource's own per-residue confidence."
                  derived="Retrieved from the prediction resource. Confidence is the resource's reported pLDDT, not anything computed here."
                  meaning="Often highly reliable for well-ordered domains and much weaker for loops, termini and disordered regions. Read confidence regionally, never as a single number for the whole model."
                  notMeaning="A predicted model is not an experimental structure. High confidence is not proof of the conformation, and predictions do not model ligands, partners or alternative states."
                />
                <ResultExplainer
                  name="Tier 3 — Existing repository homology model"
                  nature="Homology model from a repository"
                  what="A comparative model already held by a model repository, built on a template structure."
                  derived="Retrieved from the repository with its own quality estimate, such as a QMEAN score."
                  meaning="Useful when no experimental structure exists. Its reliability follows the template's quality and the target–template sequence relationship."
                  notMeaning="It is not experimental, and its quality score is the repository's estimate, not a measurement."
                />
                <ResultExplainer
                  name="Tier 4 — On-demand homology model"
                  nature="Homology model built on request"
                  what="A model constructed when you request one, against a template the platform evaluates."
                  derived="Built by the platform's modelling workflow from a template structure and the target sequence."
                  meaning="Appropriate for exploring plausible fold and approximate geometry."
                  notMeaning="It is not experimental evidence, and any confidence figure attached is a heuristic estimate — never equate it with AlphaFold pLDDT, which is produced by a different method on a different scale."
                />
                <ResultExplainer
                  name="Tier 5 — No suitable structure"
                  nature="No structural evidence"
                  what="The resources returned nothing usable for this sequence."
                  derived="Reported when no record meets the platform's criteria."
                  meaning="Structural questions about this sequence cannot be answered from the resources searched."
                  notMeaning="It does not mean the protein has no structure, and it does not mean no structure exists anywhere — resources may be incomplete, unavailable, or the sequence may be too divergent for the search used."
                />
                <ResultExplainer
                  name="Custom / user-provided structure"
                  nature="Provenance category, separate from the tiers"
                  what="A structure file you supply yourself."
                  derived="Read from your file. The platform displays it and does not assess it."
                  meaning="Use it to view and inspect your own coordinates alongside the sequence."
                  notMeaning="A PDB or mmCIF file is a file format, not a provenance claim. A user-provided file is never labelled experimental, its source and quality are not independently verified, and it sits outside the evidence hierarchy entirely."
                />
              </div>
            </>
          ),
        },
        {
          id: "mapping",
          title: "Sequence ↔ structure mapping",
          body: (
            <TutorialProse>
              <p>
                In the structural viewer you can select a residue in the structure's own sequence track and see it highlighted in
                three dimensions, and the reverse. That synchronisation uses the residue numbering and chain identifiers carried in
                the structure file itself.
              </p>
              <p className="text-foreground">
                Position 1 of your query sequence is not position 1 of a structure. Deposited structures have their own numbering,
                may begin partway through a construct, may contain insertion codes, and routinely omit residues that were not
                resolved.
              </p>
              <p>
                The current backend does not return a residue-level alignment between your query sequence and a retrieved
                structure, so the interface does not draw one. It shows the structure's own numbering, states that the query-to
                -structure correspondence is not supplied, and reports the coverage and identity figures the resource does provide.
                Guessing a mapping would be the easiest way to make a confident, wrong statement.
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
                "Separate the three kinds of number on this screen: calculated properties, empirical indices and propensities, and retrieved structural records.",
                "Read every note the platform attaches to a value; those notes carry the method's own caveats.",
                "Use molecular weight and extinction coefficient for practical planning, and treat pI, instability and aliphatic index as orientation rather than measurement.",
                "Interrogate hydropathy at more than one window before claiming a sustained hydrophobic segment.",
                "Never describe secondary-structure propensity as predicted structure in a report or a figure caption.",
                "When a structure exists, check tier, chain, identity and coverage before you transfer any structural conclusion to your sequence.",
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
                "All properties are computed from the unmodified sequence; modifications, processing, cofactors and oligomeric state are not modelled.",
                "Empirical indices come from historical datasets of mostly soluble globular proteins and transfer poorly to membrane, disordered and designed sequences.",
                "Chou–Fasman propensity is a compositional tendency, not a per-residue structural assignment.",
                "Structural searches are limited to the resources the platform queries and to their current contents.",
                "No residue-level query-to-structure alignment is available from the backend, so structural positions cannot be mapped onto your query numbering here.",
                "Nothing in this workspace is an experimental measurement.",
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
                "Bring an ORF translation over from the Translation workspace, or paste a protein sequence.",
                "Run Analyze protein and check validation and length first.",
                "Note molecular weight and extinction coefficient if you plan to quantify the protein.",
                "Read GRAVY together with the hydropathy profile, re-running at a 19-residue window if you are looking for membrane segments.",
                "Read secondary-structure propensity as composition, alongside the amino acid composition panel.",
                "Search structural evidence, then judge the best available record by its tier rather than by its rank.",
                "Open the viewer to inspect the structure, keeping the structure's own numbering in mind.",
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
                ["Calculated", "Derived deterministically from the sequence by a published formula."],
                ["Estimated", "Calculated, but with assumptions that commonly diverge from measured values — pI is the clearest example."],
                ["Empirical propensity", "A tendency tabulated from observed structures, applied to composition. Not a prediction of a specific structure."],
                ["Computational prediction", "Output of a model that infers structure, reported with the predictor's own confidence."],
                ["Experimental structure", "Coordinates determined by an experimental method such as crystallography, cryo-EM or NMR."],
                ["Repository model", "A comparative model already published in a model repository."],
                ["On-demand homology model", "A comparative model built when requested, from a template."],
                ["Heuristic confidence", "An approximate quality figure produced by a rule of thumb. Not pLDDT and not comparable to it."],
                ["pLDDT", "The per-residue confidence measure reported by AlphaFold, on its own scale."],
                ["GRAVY", "Grand average of hydropathy over a sequence."],
                ["Hydropathy window", "The number of residues averaged at each position of the hydropathy profile."],
                ["Coverage", "How much of your query sequence a structural record corresponds to."],
                ["Insertion code", "A letter appended to a residue number in a structure file, used when residues are inserted without renumbering."],
                ["Unresolved residue", "A residue present in the construct but absent from the coordinates."],
              ]}
            />
          ),
        },
      ]}
    />
  );
}

export const Route = createFileRoute("/tools/protein-analysis/tutorial")({
  head: () => ({ meta: [
    { title: "Protein Analysis Tutorial — The Reading Frame" },
    { name: "description", content: "Every protein property explained — calculation, interpretation and limits — plus the five structural evidence tiers and custom uploads." },
    { property: "og:title", content: "Protein Analysis Tutorial — The Reading Frame" },
    { property: "og:description", content: "Protein properties and structural evidence tiers explained precisely." },
    { property: "og:type", content: "article" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: ProteinTutorial,
});
