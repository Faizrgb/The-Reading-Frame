import { createFileRoute } from "@tanstack/react-router";

import { Glossary, ResultExplainer, TutorialList, TutorialProse, TutorialShell } from "@/components/workspace/tutorial";

function TranslationTutorial() {
  return (
    <TutorialShell
      tool="/tools/translation"
      toolTitle="DNA → Protein Translation"
      intro="How six-frame translation and open reading frame detection work here, what each reported field is, and what an ORF does and does not prove."
      sections={[
        {
          id: "what",
          title: "What this tool does",
          body: (
            <TutorialProse>
              <p>
                This workspace translates a nucleotide sequence into amino acids using a genetic code table you choose, in all six
                reading frames — three on the sequence as submitted and three on its reverse complement. It also reports the open
                reading frames it finds above a minimum length you set.
              </p>
              <p>
                Translation here is a deterministic character mapping: every codon is replaced by the amino acid the selected code
                table assigns to it. There is no gene prediction model, no splicing, and no use of external annotation.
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
                "You have a coding sequence and want the protein it specifies.",
                "You do not know which frame or strand is correct and want to see all six.",
                "You want to locate candidate protein-coding stretches in an unannotated sequence.",
                "You need to translate with a non-standard code table, for example a mitochondrial or bacterial-plastid table.",
                "You want a protein sequence to carry into the Protein Analysis workspace.",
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
                Submit a nucleotide sequence as raw text or FASTA, or load a file. Choose a genetic code from the list the platform
                provides — the list comes from the platform itself, so it always matches what the backend can actually apply. If
                that list cannot be retrieved, the interface falls back to the platform default table and says so.
              </p>
              <p>
                The minimum ORF length is expressed in amino acids and filters the reported ORFs only; it does not affect the
                frame translations. Lower it to see short candidates, raise it to reduce noise in long sequences.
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
                "Paste the nucleotide sequence, or press Load example.",
                "Select the genetic code that applies to the source of your sequence.",
                "Set the minimum ORF length — 30 amino acids is a common starting point.",
                "Press Translate sequence.",
                "Read the summary, then expand individual frames to see their amino acid output.",
                "Scan the ORF table, sorting your attention by length and by whether a start and stop codon are present.",
                "Optionally send an ORF to Protein Analysis with the Characterize action. This is your choice; nothing is forwarded automatically.",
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
                name="Genetic code applied"
                nature="Reported by the platform"
                what="The identifier and name of the code table used for this translation."
                derived="Selected by you and echoed back by the platform with the translation."
                meaning="Always confirm it matches the biological source. The same nucleotides give different proteins under different tables, particularly at stop codons."
                notMeaning="The platform does not infer the correct table for you, and reporting a table is not a claim that it is the right one."
              />
              <ResultExplainer
                name="Frame translation"
                nature="Calculated"
                what="The amino acid sequence produced by reading the nucleotides in one of the six frames, with its length and stop codon count."
                derived="Codons are read in non-overlapping triplets from the frame offset and mapped through the selected code table. Reverse frames are read on the reverse complement."
                meaning="A frame with very few stop codons over a long stretch is the more plausible coding frame. Stop-dense frames are usually not coding."
                notMeaning="A translated frame is not evidence that a protein is expressed. All six frames always produce a sequence."
              />
              <ResultExplainer
                name="Reverse complement"
                nature="Calculated"
                what="The submitted sequence read on the opposite strand."
                derived="Each base is complemented and the order reversed."
                meaning="Use it to check orientation or to hand the opposite strand to another tool."
                notMeaning="It does not indicate which strand is transcribed."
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
                name="Open reading frame (ORF)"
                nature="Calculated candidate"
                what="A stretch of one frame that the platform reports as an open reading frame, with its coordinates, length and codons."
                derived="Detected by scanning each frame for a run of codons consistent with the platform's ORF definition and the minimum length you set."
                meaning="Treat every ORF as a candidate. Length, presence of a start codon and presence of a terminating stop codon together make a candidate more credible."
                notMeaning="An ORF is not a gene. It is not evidence of transcription, translation, regulation or function."
              />
              <ResultExplainer
                name="ORF coordinates (nt start, nt end)"
                nature="Calculated"
                what="The position of the ORF in nucleotide coordinates."
                derived="Reported by the platform relative to the submitted sequence."
                meaning="Use coordinates to compare ORFs, to spot overlapping or nested candidates in different frames, and to relate an ORF back to the original sequence."
                notMeaning="For reverse-strand ORFs, do not assume the coordinates read left to right in the same sense as forward ORFs; read the strand field alongside them."
              />
              <ResultExplainer
                name="ORF length in nucleotides and amino acids"
                nature="Calculated"
                what="How long the candidate is, counted both ways."
                derived="Directly from the ORF span; the amino acid length follows from the codon count."
                meaning="Longer candidates are less likely to arise by chance in a random sequence, which is why the length filter exists."
                notMeaning="Length is not a probability and the platform does not report a chance-expectation statistic for ORFs."
              />
              <ResultExplainer
                name="Start codon and stop codon"
                nature="Reported by the platform"
                what="The first codon of the candidate and its terminating stop codon, when one is present."
                derived="Read from the sequence at the ORF boundaries under the selected code table."
                meaning="A candidate lacking a stop codon may be truncated by the end of the submitted sequence rather than genuinely open-ended."
                notMeaning="A canonical start codon does not establish the real translation initiation site, which depends on context this tool does not model."
              />
              <ResultExplainer
                name="ORF count"
                nature="Calculated"
                what="How many ORFs met the minimum length across all six frames."
                derived="Count of the reported candidates."
                meaning="Compare it against your threshold. A large count at a low threshold is expected, not informative."
                notMeaning="It is not a gene count."
              />
              <TutorialProse>
                <p className="text-foreground">Integration note</p>
                <p>
                  Codon usage statistics, RSCU, GC1/GC2/GC3, multi-code comparison and variant consequence prediction are not
                  exposed by the current backend translation endpoint, so this workspace does not display them. Rather than
                  calculating substitutes in the browser, the interface omits them. They will appear if and when the platform
                  reports them.
                </p>
              </TutorialProse>
            </div>
          ),
        },
        {
          id: "interpretation",
          title: "Interpretation guidance",
          body: (
            <TutorialList
              items={[
                "Pick the frame with the coherent, stop-sparse translation rather than the one that gives the answer you hoped for.",
                "Check whether an apparently incomplete ORF simply runs off the end of the sequence you submitted.",
                "Watch for overlapping and nested ORFs in different frames — the same nucleotides can support several candidates.",
                "Confirm the genetic code before drawing any conclusion about where translation stops.",
                "Move a candidate to Protein Analysis to characterize it; do not infer properties from the amino acid string by eye.",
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
                "Translation is a codon mapping. There is no model of splicing, introns, frameshifts, editing or alternative initiation.",
                "ORF detection is a deterministic scan, not a gene prediction algorithm, and carries no statistical support.",
                "The platform does not decide which frame or strand is biologically correct.",
                "Ambiguity codes in the nucleotide sequence propagate into the translation and weaken it.",
                "Circular sequences are only handled to the extent the backend supports; ORFs spanning the origin of a circular molecule may not be reported.",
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
                "Validate the nucleotide sequence in the Sequence Analysis workspace first.",
                "Translate it here with the standard table and a 30 amino acid ORF threshold.",
                "Identify the frame with the fewest stop codons and inspect its translation.",
                "Find the longest ORF in that frame and confirm it has both a start and a stop codon.",
                "Send that ORF to Protein Analysis with the Characterize action.",
                "In Protein Analysis, review its properties and then, if useful, search for structural evidence.",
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
                ["Reading frame", "One of three ways to divide a strand into consecutive codons, set by the starting offset."],
                ["Six-frame translation", "Translation in all three frames of both strands."],
                ["Codon", "A triplet of nucleotides that the genetic code maps to one amino acid or to a stop."],
                ["Genetic code table", "The mapping from codons to amino acids. Several standard tables exist for different organisms and organelles."],
                ["Open reading frame", "A stretch of a frame that could be translated without an internal stop, reported here as a candidate."],
                ["Start codon", "The codon at which translation is modelled as beginning, typically ATG under the standard table."],
                ["Stop codon", "A codon that terminates translation under the selected table."],
                ["Nested ORF", "An ORF entirely contained within the span of another."],
                ["Strand", "Which of the two complementary strands a frame is read from."],
              ]}
            />
          ),
        },
      ]}
    />
  );
}

export const Route = createFileRoute("/tools/translation/tutorial")({
  head: () => ({ meta: [
    { title: "Translation Tutorial — The Reading Frame" },
    { name: "description", content: "Learn how six-frame translation and ORF detection work, what each field means, and why an ORF is not a gene." },
    { property: "og:title", content: "Translation Tutorial — The Reading Frame" },
    { property: "og:description", content: "Six-frame translation and ORF detection explained, with interpretation limits." },
    { property: "og:type", content: "article" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: TranslationTutorial,
});
