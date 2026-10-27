import { parseMeme, parseSequences, rankSequences, scanSequences } from "./scanner.js";

self.addEventListener("message", async ({ data }) => {
  try {
    const [motifResponse, records] = await Promise.all([
      fetch(data.motifUrl),
      Promise.resolve(parseSequences(data.input)),
    ]);
    if (!motifResponse.ok) {
      throw new Error(`Could not load the motif collection at ${data.motifUrl} (${motifResponse.status}).`);
    }
    const collection = parseMeme(await motifResponse.text());
    const sequences = scanSequences(records, collection, data.pValueThreshold);
    self.postMessage({
      type: "complete",
      motifCount: collection.motifs.length,
      ranked: rankSequences(sequences, data.ranking),
      hitCount: sequences.reduce((total, record) => total + record.hits.length, 0),
    });
  } catch (error) {
    self.postMessage({ type: "error", message: error instanceof Error ? error.message : String(error) });
  }
});
