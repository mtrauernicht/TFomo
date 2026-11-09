// Seeded random DNA generator + FASTA export.
// Runs in capture phase so it replaces the old generator handler without editing app.js.

const $ = (id) => document.getElementById(id);

// mulberry32: small, fast, deterministic PRNG
function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function generate(count, length, gcPercent, seed) {
  const rand = mulberry32(seed);
  const gc = gcPercent / 100;
  const records = [];
  for (let i = 1; i <= count; i++) {
    const bases = new Array(length);
    for (let j = 0; j < length; j++) {
      const isGC = rand() < gc;
      const pick = rand() < 0.5;
      bases[j] = isGC ? (pick ? "G" : "C") : (pick ? "A" : "T");
    }
    records.push(`>random_${i}\n${bases.join("")}`);
  }
  return records.join("\n");
}

function readInt(id, fallback, min, max) {
  const n = Math.floor(Number($(id).value));
  if (!Number.isFinite(n)) return fallback;
  return Math.min(max ?? Infinity, Math.max(min, n));
}

document.addEventListener("click", (event) => {
  if (!event.target.closest("#generate-sequences")) return;
  event.stopPropagation(); // skip the old handler

  const count = readInt("random-count", 10, 1);
  const length = readInt("random-length", 100, 1);
  const gc = readInt("random-gc", 50, 0, 100);
  const seed = readInt("random-seed", 1818, -Infinity);

  const input = $("sequence-input");
  input.value = generate(count, length, gc, seed);
  input.dispatchEvent(new Event("input", { bubbles: true }));
}, true);

$("export-sequences").addEventListener("click", () => {
  const text = $("sequence-input").value.trim();
  if (!text) return;
  const blob = new Blob([text + "\n"], { type: "text/plain" });
  const url = URL.createObjectURL(blob);
  const a = Object.assign(document.createElement("a"), { href: url, download: "sequences.fasta" });
  document.body.appendChild(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
});