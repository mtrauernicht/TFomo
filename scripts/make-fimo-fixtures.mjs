// Regenerates tests/fixtures from the real FIMO binary (MEME Suite). Requires `fimo` on PATH.
//   node scripts/make-fimo-fixtures.mjs
import { execFileSync } from "node:child_process";
import { mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const root = resolve(dirname(fileURLToPath(import.meta.url)), "..");
const motifFile = join(root, "motifDB", "JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt");
const fixtureDir = join(root, "tests", "fixtures");
const P_THRESHOLD = "1e-3";

// Small seeded generator so the fixture sequences are reproducible.
function mulberry32(seed) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function randomSequence(random, length, gc) {
  let sequence = "";
  for (let i = 0; i < length; i += 1) {
    const isGc = random() < gc;
    sequence += isGc ? (random() < 0.5 ? "G" : "C") : (random() < 0.5 ? "A" : "T");
  }
  return sequence;
}

const random = mulberry32(20261026);
const records = [
  ["example_1", "ACGTGACTAGCTAGCTACGATCGATCGTACGTAGCTAGCATCGATCG"],
  ["example_2", "TTGACCATGATTACGCCAAGCTTGGTACCGAGCTCG"],
  ["random_gc50", randomSequence(random, 400, 0.5)],
  ["random_gc65", randomSequence(random, 300, 0.65)],
];
const fasta = records.map(([name, sequence]) => `>${name}\n${sequence}\n`).join("");

mkdirSync(fixtureDir, { recursive: true });
const fastaPath = join(fixtureDir, "sequences.fa");
writeFileSync(fastaPath, fasta);

const output = execFileSync("fimo", [
  "--text", "--verbosity", "1", "--thresh", P_THRESHOLD, "--max-stored-scores", "10000000",
  motifFile, fastaPath,
], { encoding: "utf8", maxBuffer: 1 << 28, cwd: root, stdio: ["ignore", "pipe", "ignore"] });
const version = execFileSync("fimo", ["--version"], { encoding: "utf8" }).trim();
writeFileSync(join(fixtureDir, "fimo-output.tsv"), output);
writeFileSync(join(fixtureDir, "fimo-meta.json"), `${JSON.stringify({ fimoVersion: version, pValueThreshold: Number(P_THRESHOLD) }, null, 2)}\n`);
console.log(`FIMO ${version}: ${output.trim().split("\n").length - 1} hits written to tests/fixtures/fimo-output.tsv`);
console.log(`Motif file: ${readFileSync(motifFile, "utf8").match(/^MOTIF /gm).length} motifs`);
