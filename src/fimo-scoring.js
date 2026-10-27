// Reimplementation of FIMO's motif scoring and p-value calculation (MEME Suite 5.x,
// src/pssm.c, src/fimo.c, src/motif.c). Constants and rounding follow the original
// so scores and p-values reproduce FIMO output.

export const FIMO_SCORE_RANGE = 1000;
export const FIMO_MOTIF_PSEUDOCOUNT = 0.1;
export const DEFAULT_SITE_COUNT = 20;

// FIMO's default background is the NRDB DNA composition (A .281774, C .222020,
// G .228876, T .267330), averaged with its complement when both strands are scanned.
export const FIMO_DEFAULT_BACKGROUND = [
  (0.281774 + 0.26733) / 2,
  (0.22202 + 0.228876) / 2,
  (0.22202 + 0.228876) / 2,
  (0.281774 + 0.26733) / 2,
];

// FIMO computes log2(x) as ln(x) * 1.44269504 (a truncated constant).
const LOG2_FACTOR = 1.44269504;

/**
 * Builds integer-scaled forward and reverse-complement score matrices for a motif
 * and the exact score distribution under a 0-order background model.
 */
export function buildScoring(motif, background, pseudocount = FIMO_MOTIF_PSEUDOCOUNT) {
  const width = motif.matrix.length;
  const sites = motif.nsites > 0 ? motif.nsites : DEFAULT_SITE_COUNT;
  const totalCount = sites + pseudocount;

  const logOdds = new Float64Array(width * 4);
  let small = Infinity;
  let large = -Infinity;
  for (let position = 0; position < width; position += 1) {
    for (let base = 0; base < 4; base += 1) {
      const count = motif.matrix[position][base] * sites + pseudocount * background[base];
      const value = Math.log(count / totalCount / background[base]) * LOG2_FACTOR;
      logOdds[position * 4 + base] = value;
      if (value < small) small = value;
      if (value > large) large = value;
    }
  }

  if (large === small) small = large - 1;
  const offset = Math.floor(small);
  const scale = Math.floor(FIMO_SCORE_RANGE / (large - offset));

  const forward = new Int32Array(width * 4);
  for (let cell = 0; cell < forward.length; cell += 1) {
    const scaled = (logOdds[cell] - offset) * scale;
    forward[cell] = scaled >= 0 ? Math.trunc(scaled + 0.5) : Math.trunc(scaled - 0.5);
  }

  // Complement of base b is 3 - b for the A, C, G, T ordering.
  const reverse = new Int32Array(width * 4);
  for (let position = 0; position < width; position += 1) {
    for (let base = 0; base < 4; base += 1) {
      reverse[position * 4 + base] = forward[(width - 1 - position) * 4 + (3 - base)];
    }
  }

  const { pvalues, minScore } = buildPvalueTable(forward, width, background);
  return { width, scale, offset, forward, reverse, pvalues, minScore };
}

// pvalues[k] = Pr(scaled score >= minScore + k); the table is shifted by the smallest
// achievable score so that its size is the score span rather than width * range.
function buildPvalueTable(scores, width, background) {
  const positionMin = new Int32Array(width);
  const positionSpan = new Int32Array(width);
  let size = 1;
  let minScore = 0;
  for (let position = 0; position < width; position += 1) {
    let min = Infinity;
    let max = -Infinity;
    for (let base = 0; base < 4; base += 1) {
      const value = scores[position * 4 + base];
      if (value < min) min = value;
      if (value > max) max = value;
    }
    positionMin[position] = min;
    positionSpan[position] = max - min;
    minScore += min;
    size += max - min;
  }

  let current = new Float64Array(size);
  let next = new Float64Array(size);
  current[0] = 1;
  let top = 0;
  for (let position = 0; position < width; position += 1) {
    const newTop = top + positionSpan[position];
    next.fill(0, 0, newTop + 1);
    for (let base = 0; base < 4; base += 1) {
      const shift = scores[position * 4 + base] - positionMin[position];
      const probability = background[base];
      for (let k = 0; k <= top; k += 1) {
        const value = current[k];
        if (value !== 0) next[k + shift] += value * probability;
      }
    }
    [current, next] = [next, current];
    top = newTop;
  }

  for (let k = top - 1; k >= 0; k -= 1) {
    current[k] = Math.min(1, current[k] + current[k + 1]);
  }
  return { pvalues: current.subarray(0, top + 1), minScore };
}

/** Smallest integer score whose p-value is at or below the threshold, or null if none. */
export function minimumSignificantScore(scoring, pThreshold) {
  const { pvalues, minScore } = scoring;
  for (let k = 0; k < pvalues.length; k += 1) {
    if (pvalues[k] <= pThreshold) return minScore + k;
  }
  return null;
}

export function pvalueForScore(scoring, scaledScore) {
  return scoring.pvalues[scaledScore - scoring.minScore];
}

/** Converts an integer window score to FIMO's reported log-odds score in bits. */
export function bitsForScore(scoring, scaledScore) {
  return scaledScore / scoring.scale + scoring.width * scoring.offset;
}
