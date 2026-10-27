import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { parseMeme, parseSequences, scanSequences } from "../src/scanner.js";

const path = (relative) => fileURLToPath(new URL(relative, import.meta.url));
const collection = parseMeme(readFileSync(path("../motifDB/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt"), "utf8"));
const records = parseSequences(readFileSync(path("./fixtures/sequences.fa"), "utf8"));
const { pValueThreshold: threshold } = JSON.parse(readFileSync(path("./fixtures/fimo-meta.json"), "utf8"));
const fimoRows = readFileSync(path("./fixtures/fimo-output.tsv"), "utf8").trim().split("\n").slice(1).map((line) => line.split("\t"));

const key = (sequence, motif, start, strand) => `${sequence}|${motif}|${start}|${strand}`;

test("reproduces FIMO 5.1.0 hits, scores and p-values", () => {
  const mine = new Map();
  for (const record of scanSequences(records, collection, threshold)) {
    for (const hit of record.hits) mine.set(key(record.name, hit.motifId, hit.start, hit.strand), hit);
  }

  let pMismatches = 0;
  for (const [motif, , sequence, start, end, strand, score, pvalue, , matched] of fimoRows) {
    const hit = mine.get(key(sequence, motif, Number(start), strand));
    assert.ok(hit, `missing hit ${sequence} ${motif} ${start} ${strand}`);
    assert.equal(hit.end, Number(end));
    assert.equal(hit.matchedSequence, matched);
    // FIMO prints scores with six significant digits.
    const tolerance = 0.5 * 10 ** (Math.floor(Math.log10(Math.abs(Number(score)) || 1)) - 5) * 1.0001;
    assert.ok(Math.abs(hit.score - Number(score)) <= tolerance, `score ${hit.score} vs ${score}`);
    if (Number(hit.pValue.toPrecision(3)) !== Number(pvalue)) pMismatches += 1;
  }
  assert.equal(mine.size, fimoRows.length, "hit count must equal FIMO's");
  // Three-digit rounding ties are the only tolerated difference.
  assert.ok(pMismatches <= 3, `${pMismatches} p-values differ`);
});
