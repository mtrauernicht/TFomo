import { MAX_BASES, MAX_SEQUENCES, rankSequences } from "./scanner.js";

const motifUrl = new URL("../motifDB/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt", import.meta.url).href;
const input = document.querySelector("#sequence-input");
const fileInput = document.querySelector("#sequence-file");
const scanButton = document.querySelector("#scan-button");
const pThreshold = document.querySelector("#p-threshold");
const errorMessage = document.querySelector("#input-error");
const resultsSection = document.querySelector("#results-section");
const sequenceList = document.querySelector("#sequence-list");
const sequenceDetail = document.querySelector("#sequence-detail");
const allHitsTable = document.querySelector("#hits-table");
const tableNote = document.querySelector("#table-note");
const allHitsCount = document.querySelector("#all-hits-count");
const summaryStrip = document.querySelector("#summary-strip");
const thresholdValue = document.querySelector("#threshold-value");
const rankSelect = document.querySelector("#rank-by");
const worker = new Worker(new URL("./scan-worker.js", import.meta.url), { type: "module" });
let latestResults = null;
let selectedIndex = null;

function formatThreshold() {
  return `1e-${Number(pThreshold.value)}`;
}

function updateThreshold() {
  const value = formatThreshold();
  thresholdValue.value = value;
  pThreshold.setAttribute("aria-valuetext", value);
}

function setError(message = "") {
  errorMessage.textContent = message;
  errorMessage.hidden = !message;
}

function escapeHtml(value) {
  return String(value).replace(/[&<>"']/g, (character) => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;",
  })[character]);
}

function formatPValue(p) {
  return p.toExponential(2);
}

function formatScore(score) {
  return score.toFixed(2);
}

function renderDetail(record) {
  if (!record) {
    sequenceDetail.innerHTML = '<div class="empty-detail"><span>↙</span><p>Select a sequence to inspect its highest-scoring motif hits.</p></div>';
    return;
  }
  const bestHits = [...record.hits].sort((a, b) => a.pValue - b.pValue || b.score - a.score).slice(0, 10);
  const bars = bestHits.map((hit, index) => {
  const seq = record.sequence;
  const before = seq.slice(0, hit.start - 1);
  const match = seq.slice(hit.start - 1, hit.end);
  const after = seq.slice(hit.end);
  return `
    <div class="track-row" data-hit-index="${index}">
      <div class="track-head">
        <span class="track-label">${escapeHtml(hit.motifName)}</span>
        <span class="track-position">${hit.start}–${hit.end} (${hit.strand})</span>
      </div>
      <div class="dna-line" title="${escapeHtml(hit.motifName)}: ${hit.start}–${hit.end}">${escapeHtml(before)}<mark class="dna-hit color-${index % 8}">${escapeHtml(match)}</mark>${escapeHtml(after)}</div>
    </div>`;
}).join("");
const rows = bestHits.map((hit, index) => `
    <tr class="hit-row" data-hit-index="${index}"><td>${escapeHtml(hit.motifId)}</td><td>${escapeHtml(hit.motifName)}</td><td class="consensus">${escapeHtml(hit.consensus)}</td><td>${hit.start}–${hit.end}</td><td>${hit.strand}</td><td>${formatScore(hit.score)}</td><td>${formatPValue(hit.pValue)}</td></tr>`).join("");
  sequenceDetail.innerHTML = `
    <div class="detail-title"><div><h3>${escapeHtml(record.name)}</h3></div><span class="hit-pill">${record.hits.length} hits</span></div>
    ${bestHits.length ? `<div class="track" role="img" aria-label="Locations of the top motif hits along the sequence">${bars}</div>
    <div class="top-hit-table"><div class="list-heading"><h4>Top motif hits</h4><span>By p-value</span></div>
    <div class="table-wrap"><table><thead><tr><th>Motif ID</th><th>TF</th><th>Consensus</th><th>Position</th><th>Strand</th><th>Score</th><th>p-value</th></tr></thead><tbody>${rows}</tbody></table></div></div>`
      : '<div class="no-hits">No sites passed this p-value threshold.</div>'}`;
    const track = sequenceDetail.querySelector(".track");
  if (track) {
    const tableRows = sequenceDetail.querySelectorAll("tr.hit-row");
    const trackRows = track.querySelectorAll(".track-row");
    tableRows.forEach((tableRow) => {
      tableRow.addEventListener("click", () => {
        const wasActive = tableRow.classList.contains("active");
        tableRows.forEach((row) => row.classList.remove("active"));
        trackRows.forEach((row) => row.classList.remove("active"));
        track.classList.toggle("has-focus", !wasActive);
        if (!wasActive) {
          tableRow.classList.add("active");
          trackRows[Number(tableRow.dataset.hitIndex)].classList.add("active");
        }
      });
    });
  }
}




function renderResults(result) {
  latestResults = result;
  resultsSection.hidden = false;
  const totalSequences = result.ranked.length;
  const topRecords = result.ranked.slice(0, 10);
  if (!topRecords.some((record) => record.index === selectedIndex)) selectedIndex = topRecords[0]?.index ?? null;

  summaryStrip.innerHTML = `
    <div><strong>${totalSequences}</strong><span>sequences scanned</span></div>
    <div><strong>${result.motifCount.toLocaleString()}</strong><span>motifs searched</span></div>
    <div><strong>${result.hitCount.toLocaleString()}</strong><span>sites above threshold</span></div>
    <div><strong>${formatThreshold()}</strong><span>p-value threshold</span></div>`;

  sequenceList.innerHTML = topRecords.map((record, position) => `
    <button class="sequence-item ${record.index === selectedIndex ? "selected" : ""}" type="button" data-sequence-index="${record.index}">
      <span class="rank-number">${String(position + 1).padStart(2, "0")}</span>
      <span class="sequence-item-name">${escapeHtml(record.name)}<small>${record.sequence.length.toLocaleString()} bp</small></span>
      <span class="sequence-item-score">${record.hits.length}<small>hits</small></span>
    </button>`).join("");
  sequenceList.querySelectorAll("[data-sequence-index]").forEach((button) => {
    button.addEventListener("click", () => {
      selectedIndex = Number(button.dataset.sequenceIndex);
      renderResults(latestResults);
    });
  });
  renderDetail(topRecords.find((record) => record.index === selectedIndex));

  const allHits = result.ranked.flatMap((record) => record.hits.map((hit) => ({ ...hit, sequenceName: record.name })))
    .sort((a, b) => a.sequenceIndex - b.sequenceIndex || a.start - b.start || b.score - a.score);
  allHitsCount.textContent = `${allHits.length.toLocaleString()} sites`;
  const visibleHits = allHits.slice(0, 1000);
  allHitsTable.innerHTML = visibleHits.map((hit) => `
    <tr><td>${escapeHtml(hit.sequenceName)}</td><td>${escapeHtml(hit.motifId)}</td><td>${escapeHtml(hit.motifName)}</td><td class="consensus">${escapeHtml(hit.consensus)}</td><td>${hit.start}</td><td>${hit.end}</td><td>${hit.strand}</td><td>${formatScore(hit.score)}</td><td>${formatPValue(hit.pValue)}</td></tr>`).join("");
  tableNote.textContent = allHits.length > visibleHits.length
    ? `Showing the first ${visibleHits.length.toLocaleString()} sites here. Download the CSV for all ${allHits.length.toLocaleString()} sites.`
    : allHits.length ? "All matching sites are shown above." : "No sites passed this p-value threshold.";
}

function makeCsv() {
  if (!latestResults) return;
  const fields = ["sequence", "motif_id", "transcription_factor", "consensus", "start", "end", "strand", "score", "p_value"];
const rows = latestResults.ranked.flatMap((record) => record.hits.map((hit) => [
  record.name, hit.motifId, hit.motifName, hit.consensus, hit.start, hit.end, hit.strand, formatScore(hit.score), hit.pValue.toPrecision(3),
]));
  const csvEscape = (value) => `"${String(value).replaceAll('"', '""')}"`;
  const csv = [fields, ...rows].map((row) => row.map(csvEscape).join(",")).join("\r\n");
  const url = URL.createObjectURL(new Blob([csv], { type: "text/csv;charset=utf-8" }));
  const link = document.createElement("a");
  link.href = url;
  link.download = "tfomo-hits.csv";
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

document.querySelector("#clear-input").addEventListener("click", () => {
  input.value = "";
  input.focus();
  setError();
});

document.querySelector("#upload-input").addEventListener("click", () => {
  fileInput.click();
});

fileInput.addEventListener("change", async () => {
  const [file] = fileInput.files ?? [];
  if (!file) return;
  try {
    input.value = await file.text();
    setError();
  } catch (error) {
    setError(`Could not read the selected file: ${error instanceof Error ? error.message : String(error)}`);
  } finally {
    fileInput.value = "";
  }
});

document.querySelector("#generate-sequences").addEventListener("click", () => {
  const count = Number(document.querySelector("#random-count").value);
  const length = Number(document.querySelector("#random-length").value);
  const gc = Number(document.querySelector("#random-gc").value);
  if (!Number.isInteger(count) || count < 1 || count > MAX_SEQUENCES ||
      !Number.isInteger(length) || length < 1 || length > 10_000 ||
      !Number.isFinite(gc) || gc < 0 || gc > 100 ||       count * length > MAX_BASES) {
    setError("Choose 1–10,000 sequences, a length of 1–10,000, and keep the total at or below 1,000,000 bases.");
    return;
  }
  const gcCount = Math.round(length * gc / 100);
  const bases = [..."G".repeat(Math.floor(gcCount / 2)), ..."C".repeat(gcCount - Math.floor(gcCount / 2)),
    ..."A".repeat(Math.floor((length - gcCount) / 2)), ..."T".repeat(length - gcCount - Math.floor((length - gcCount) / 2))];
  const records = Array.from({ length: count }, (_, index) => {
    const shuffled = [...bases];
    for (let i = shuffled.length - 1; i > 0; i -= 1) {
      const j = Math.floor(Math.random() * (i + 1));
      [shuffled[i], shuffled[j]] = [shuffled[j], shuffled[i]];
    }
    return `>random_${String(index + 1).padStart(3, "0")} GC=${gc}%\n${shuffled.join("")}`;
  });
  input.value = records.join("\n");
  setError();
});

pThreshold.addEventListener("input", updateThreshold);
updateThreshold();

scanButton.addEventListener("click", () => {
  setError();
  scanButton.disabled = true;
  scanButton.classList.add("loading");
  scanButton.innerHTML = '<span class="spinner" aria-hidden="true"></span> Scanning…';
  worker.postMessage({
    input: input.value,
    pValueThreshold: 10 ** -Number(pThreshold.value),
    ranking: rankSelect.value,
    motifUrl,
  });
});

rankSelect.addEventListener("change", () => {
  if (!latestResults) return;
  latestResults.ranked = rankSequences(latestResults.ranked, rankSelect.value);
  selectedIndex = null;
  renderResults(latestResults);
});

document.querySelector("#download-csv").addEventListener("click", makeCsv);

worker.addEventListener("message", ({ data }) => {
  scanButton.disabled = false;
  scanButton.classList.remove("loading");
  scanButton.innerHTML = '<span aria-hidden="true">↗</span> Scan sequences';
  if (data.type === "error") {
    setError(data.message);
    return;
  }
  setError();
  renderResults(data);
});

worker.addEventListener("error", (event) => {
  scanButton.disabled = false;
  scanButton.classList.remove("loading");
  scanButton.innerHTML = '<span aria-hidden="true">↗</span> Scan sequences';
  setError(`The scan worker failed: ${event.message}`);
});

fetch(motifUrl).then((response) => {
  if (!response.ok) throw new Error(`HTTP ${response.status}`);
  return response.text();
}).then((text) => {
  const count = (text.match(/^MOTIF /gm) ?? []).length;
  document.querySelector("#motif-status").textContent = `Loaded JASPAR (${count.toLocaleString()} motifs)`;
  scanButton.disabled = false;
}).catch((error) => {
  document.querySelector("#motif-status").textContent = "Motif collection unavailable";
  setError(`Could not load the motif collection at ${motifUrl}: ${error.message}. Start a local web server from the project folder and reload.`);
});
