import { createFileRoute } from "@tanstack/react-router";

import { Glossary, ResultExplainer, TutorialList, TutorialProse, TutorialShell } from "@/components/workspace/tutorial";

function SequenceTutorial() {
  return (
    <TutorialShell
      tool="/tools/sequence-analysis"
      toolTitle="Sequence Analysis & Alignment"
      intro="How to submit a nucleotide sequence, what each reported value is, how it is calculated, and where interpretation should stop."
      sections={[
        {
          id: "what",
          title: "What this tool does",
          body: (
            <TutorialProse>
              <p>
                This workspace inspects a single nucleotide sequence and reports its composition, and it aligns two nucleotide
                sequences against each other. Everything shown is computed from the characters you submit — the tool does not look
                anything up in an external database and makes no claim about the biological origin of the sequence.
              </p>
              <p>
                It has two modes. <strong className="text-foreground">Composition</strong> validates and describes one sequence.
                <strong className="text-foreground"> Alignment</strong> compares two sequences using a pairwise algorithm and
                reports how similar they are, position by position.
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
                "You received a sequence and want to confirm it is readable, unambiguous and the length you expected.",
                "You want the GC content of a region before designing anything that depends on it.",
                "You want to know whether two sequences are the same, nearly the same, or unrelated at the nucleotide level.",
                "You suspect one of two sequences is in the opposite orientation and want to test the reverse complement.",
                "You want the base composition of a construct before translating it in the Translation workspace.",
              ]}
            />
          ),
        },
        {
          id: "input",
          title: "Input requirements",
          body: (
            <>
              <TutorialProse>
                <p>
                  Paste a raw nucleotide sequence or a FASTA record, or load a plain-text or FASTA file. If you leave the input type
                  on automatic, the platform decides from the text itself: a leading <code className="font-mono">&gt;</code> line is
                  treated as a FASTA header. You can force either interpretation if the automatic choice is wrong.
                </p>
                <p>
                  Whitespace and line breaks are ignored. Characters the platform cannot interpret are reported back to you as
                  invalid characters rather than silently dropped, and IUPAC ambiguity codes are counted separately from A, T, G
                  and C. Alignment needs two sequences; both follow the same rules.
                </p>
              </TutorialProse>
              <TutorialProse>
                <p className="text-foreground">
                  Only the formats the platform actually accepts are offered in the interface. If a submission is rejected, the
                  message shown is the platform's own validation message, not a guess.
                </p>
              </TutorialProse>
            </>
          ),
        },
        {
          id: "steps",
          title: "Step-by-step usage",
          body: (
            <TutorialList
              ordered
              items={[
                "Choose Composition or Alignment at the top of the workspace.",
                "Paste your sequence, or press Load example to see a working submission.",
                "Leave the input type on automatic unless you know the text is being read the wrong way.",
                "For alignment, choose global or local, and adjust the scoring parameters only if you have a reason to.",
                "Press the primary action — Analyze sequence, or Align sequences.",
                "Read the summary values first, then open the detailed sections beneath them.",
                "Open Provenance if you need the identifiers and software version behind the numbers.",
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
                name="Validation outcome"
                nature="Reported by the platform"
                what="Whether the submitted text was accepted as a nucleotide sequence, together with any errors, warnings and normalisation notes."
                derived="The platform checks each character against the accepted nucleotide and IUPAC ambiguity alphabet and records what it changed while cleaning the input."
                meaning="A valid result means the text was readable. Warnings are worth reading even when the sequence is valid — they often explain an unexpected length or composition."
                notMeaning="Validity says nothing about whether the sequence is real, correctly assembled, or from the organism you think it is."
              />
              <ResultExplainer
                name="Length"
                nature="Calculated"
                what="The number of nucleotides in the cleaned sequence."
                derived="Counted after whitespace removal and normalisation, so it can differ from the character count of the text you pasted."
                meaning="Compare it to the length you expected. A length that is not a multiple of three matters if you intend to translate the sequence as a complete coding region."
                notMeaning="It is not the length of a gene or a genome unless that is what you submitted."
              />
              <ResultExplainer
                name="Nucleotide composition and GC / AT content"
                nature="Calculated"
                what="Counts and percentages for A, T, G and C, and the combined GC and AT percentages."
                derived="Direct counts over the cleaned sequence, divided by its length. Ambiguity codes are excluded from the four base counts and reported separately."
                meaning="GC content is a descriptive property of the sequence. It varies by organism and by region, and it affects the melting behaviour of the duplex."
                notMeaning="A particular GC value does not identify an organism, and it does not classify a region as coding or non-coding."
              />
              <ResultExplainer
                name="Ambiguous bases"
                nature="Calculated"
                what="How many positions carry an IUPAC ambiguity code, and which codes they are."
                derived="Counted per code over the cleaned sequence."
                meaning="Ambiguity usually reflects uncertainty in the upstream data — base calling, consensus building or manual masking. High counts weaken every downstream conclusion."
                notMeaning="An ambiguity code is not a variant call and not evidence of heterozygosity."
              />
              <ResultExplainer
                name="Sequence hash"
                nature="Calculated identifier"
                what="A fixed-length digest of the cleaned sequence."
                derived="Computed by the platform from the normalised sequence characters."
                meaning="Two submissions with the same hash are the same cleaned sequence. Use it to confirm you are looking at the same input across analyses."
                notMeaning="It is not a database accession and carries no biological information."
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
                  The alignment workspace is the advanced half of this tool. It reports the alignment itself and a set of summary
                  statistics describing it.
                </p>
              </TutorialProse>
              <ResultExplainer
                name="Alignment type and algorithm"
                nature="Reported by the platform"
                what="Whether the comparison was global (end to end) or local (best-scoring sub-region), and which algorithm produced it."
                derived="Chosen by you; the platform reports the algorithm it actually ran."
                meaning="Use global when you expect the two sequences to correspond over their whole length, and local when you expect a shared region inside otherwise different sequences."
                notMeaning="Neither choice makes an alignment biologically meaningful; an alignment is always produced, even for unrelated sequences."
              />
              <ResultExplainer
                name="Score"
                nature="Calculated"
                what="The total score of the reported alignment under the scoring parameters you supplied."
                derived="Sum of match rewards, mismatch penalties and gap open/extend penalties over the aligned positions."
                meaning="Only comparable between alignments that used the same parameters and sequences of similar length."
                notMeaning="It is not a probability, not an E-value, and not a measure of homology."
              />
              <ResultExplainer
                name="Identity, similarity and gap percentage"
                nature="Calculated"
                what="The proportion of aligned positions that match, that are considered similar, and that are gaps."
                derived="Counted over the reported alignment columns and divided by the alignment length."
                meaning="Read identity together with coverage. High identity over a short aligned region is a weaker observation than moderate identity over the full length."
                notMeaning="Sequence identity is not proof of homology, shared function or common ancestry."
              />
              <ResultExplainer
                name="Coverage of each sequence"
                nature="Calculated"
                what="How much of sequence A and of sequence B is contained in the aligned region."
                derived="Aligned span of each sequence divided by that sequence's length."
                meaning="Low coverage with high identity usually means a short shared motif or repeat rather than a global relationship."
                notMeaning="Coverage does not indicate which sequence is the reference or which is truncated."
              />
              <ResultExplainer
                name="Conserved and variable regions"
                nature="Calculated from the alignment"
                what="Spans of the alignment that the platform reports as conserved or variable."
                derived="Derived from the match/mismatch pattern of the alignment columns."
                meaning="Useful for locating where two sequences agree and where they diverge."
                notMeaning="Conservation here is a property of this two-sequence comparison only — it is not evolutionary conservation across a family."
              />
              <ResultExplainer
                name="Reverse-complement comparison"
                nature="Calculated"
                what="The result of aligning sequence B in its reverse-complement orientation, when you request it."
                derived="Sequence B is reverse complemented before alignment; everything else is unchanged."
                meaning="A much better alignment in this orientation indicates the two sequences were supplied on opposite strands."
                notMeaning="It does not establish which orientation is biologically correct."
              />
            </div>
          ),
        },
        {
          id: "interpretation",
          title: "Interpretation guidance",
          body: (
            <TutorialList
              items={[
                "Read validation first. Errors, warnings and ambiguity counts change how much weight every other number deserves.",
                "Treat composition values as descriptions of the text you submitted, not as conclusions about an organism.",
                "When comparing sequences, always read identity, coverage and alignment length together — any one alone is misleading.",
                "Keep scoring parameters constant when you compare several alignments; scores are not portable across parameter sets.",
                "Record the analysis identifier and sequence hash if you intend to cite or revisit a result.",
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
                "Composition and alignment are computed from the submitted characters only; there is no database search and no taxonomic assignment.",
                "Pairwise alignment compares exactly two sequences. It is not a multiple alignment and not a homology search.",
                "No statistical significance is attached to an alignment score — the platform does not compute an E-value for pairwise alignments.",
                "Ambiguity codes reduce the reliability of composition figures and of the alignment in the affected positions.",
                "Results describe nucleotides. Any statement about protein product requires the Translation workspace.",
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
                "Paste a candidate coding region and run Analyze sequence.",
                "Confirm the sequence is valid, note the length and check the ambiguity count is zero or explainable.",
                "Note the GC content, and read any composition warning the platform attaches.",
                "Switch to Alignment and compare the same sequence to a reference you already trust, globally.",
                "If identity is poor, enable the reverse-complement option and align again to rule out an orientation problem.",
                "When the sequence looks sound, move to the Translation workspace to inspect reading frames and ORFs.",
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
                ["Cleaned sequence", "The sequence after whitespace removal and normalisation. All reported values are computed from it."],
                ["IUPAC ambiguity code", "A single letter standing for several possible bases, for example N for any base or R for A or G."],
                ["GC content", "The percentage of positions that are G or C."],
                ["Global alignment", "An alignment that spans both sequences from end to end."],
                ["Local alignment", "An alignment of the best-scoring sub-region of each sequence."],
                ["Gap open / gap extend", "The penalty for starting a gap and for making an existing gap one position longer."],
                ["Identity", "The percentage of aligned columns in which the two sequences carry the same base."],
                ["Coverage", "The percentage of one sequence that the aligned region spans."],
                ["Reverse complement", "The sequence read on the opposite strand, in the opposite direction."],
                ["Provenance", "The record of which method, version and identifiers produced a result."],
              ]}
            />
          ),
        },
      ]}
    />
  );
}

export const Route = createFileRoute("/tools/sequence-analysis/tutorial")({
  head: () => ({ meta: [
    { title: "Sequence Analysis Tutorial — The Reading Frame" },
    { name: "description", content: "Learn what every sequence composition and pairwise alignment result means, how it is calculated and how far it can be interpreted." },
    { property: "og:title", content: "Sequence Analysis Tutorial — The Reading Frame" },
    { property: "og:description", content: "Every sequence composition and alignment result explained, with interpretation limits." },
    { property: "og:type", content: "article" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: SequenceTutorial,
});
