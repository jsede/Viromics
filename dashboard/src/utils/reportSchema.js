/**
 * Schema v2.1.0 / v2.0.0 report accessors, v1 graceful fallbacks, validation, and formatting helpers.
 */

export const DEFAULT_QC_THRESHOLDS = {
  pass_depth: 100,
  pass_breadth: 95.0,
  pass_max_n: 5.0,
  warn_depth: 25,
  warn_breadth: 80.0,
  warn_max_n: 10.0,
};

const VALID_QC_TIERS = new Set(['PASS', 'WARN', 'FAIL']);

function isNumOrNull(val) {
  return val === null || (typeof val === 'number' && !Number.isNaN(val));
}

export function validateUploadJSON(data) {
  if (!data || typeof data !== 'object' || Array.isArray(data)) {
    throw new Error('Report must be a JSON object.');
  }
  if (!data.run_id || typeof data.run_id !== 'string') {
    throw new Error("Missing or invalid 'run_id' in report.");
  }
  if (data.min_coverage_threshold === undefined || typeof data.min_coverage_threshold !== 'number') {
    throw new Error("Missing or invalid 'min_coverage_threshold' in report.");
  }

  const refs = getReferencesList(data);
  if (refs.length === 0) {
    throw new Error("Missing or invalid 'references' list in report.");
  }
  refs.forEach((ref, idx) => {
    if (!ref.name || typeof ref.name !== 'string') {
      throw new Error(`Reference at index ${idx} is missing 'name'.`);
    }
    if (typeof ref.length !== 'number' || ref.length < 0) {
      throw new Error(`Reference '${ref.name}' is missing valid 'length'.`);
    }
  });

  if (!data.samples || !Array.isArray(data.samples)) {
    throw new Error("Missing or invalid 'samples' list in report.");
  }

  data.samples.forEach((s, idx) => {
    const sId = s.sample_id || `index_${idx}`;
    if (!s.sample_id || typeof s.sample_id !== 'string') {
      throw new Error(`Sample at index ${idx} is missing 'sample_id'.`);
    }
    if (!s.qc || typeof s.qc !== 'object') {
      throw new Error(`Sample '${sId}' is missing 'qc' dictionary.`);
    }
    if (!s.coverage || typeof s.coverage !== 'object') {
      throw new Error(`Sample '${sId}' is missing 'coverage' dictionary.`);
    }
    if (!s.consensus || typeof s.consensus !== 'object') {
      throw new Error(`Sample '${sId}' is missing 'consensus' dictionary.`);
    }

    ['raw_reads', 'raw_bases', 'trimmed_reads', 'trimmed_bases'].forEach((key) => {
      if (typeof s.qc[key] !== 'number' || Number.isNaN(s.qc[key])) {
        throw new Error(`Sample '${sId}' QC is missing or has invalid number for '${key}'.`);
      }
    });

    ['q30_rate_raw', 'q30_rate_trimmed', 'duplication_rate'].forEach((key) => {
      if (s.qc[key] === undefined || !isNumOrNull(s.qc[key])) {
        throw new Error(`Sample '${sId}' QC has invalid value for nullable metric '${key}'.`);
      }
    });

    const covEntries =
      s.coverage.mean_depth !== undefined ? { __flat__: s.coverage } : s.coverage;
    Object.entries(covEntries).forEach(([refName, cov]) => {
      if (!cov || typeof cov !== 'object') {
        throw new Error(`Sample '${sId}' is missing coverage data for reference '${refName}'.`);
      }
      if (typeof cov.mean_depth !== 'number') {
        throw new Error(`Sample '${sId}' coverage for '${refName}' is missing 'mean_depth'.`);
      }
      if (!Array.isArray(cov.coverage_profile)) {
        throw new Error(`Sample '${sId}' coverage_profile for '${refName}' must be a list.`);
      }
      if (
        cov.coverage_breadth_min_cov === undefined &&
        cov.coverage_breadth_10x === undefined &&
        cov.callable_breadth_min_cov === undefined
      ) {
        throw new Error(`Sample '${sId}' coverage for '${refName}' is missing breadth metrics.`);
      }
    });

    const consEntries =
      s.consensus.sequence !== undefined ? { __flat__: s.consensus } : s.consensus;
    Object.entries(consEntries).forEach(([refName, cons]) => {
      if (!cons || typeof cons !== 'object') {
        throw new Error(`Sample '${sId}' is missing consensus data for reference '${refName}'.`);
      }
      ['length', 'gc_content', 'n_content', 'sequence'].forEach((key) => {
        if (cons[key] === undefined) {
          throw new Error(`Sample '${sId}' consensus for '${refName}' is missing '${key}'.`);
        }
      });
    });
    [
      'consensus_large_indels',
      'di_junctions',
      'ambiguous_indel_regions',
      'ambiguous_mask_intervals',
      'orphan_clip_warnings',
      'tandem_duplications',
    ].forEach((optKey) => {
      if (s[optKey] !== undefined && !Array.isArray(s[optKey])) {
        throw new Error(`Sample '${sId}' optional field '${optKey}' must be a list.`);
      }
    });
  });

  if (data.control_contamination_alerts !== undefined && !Array.isArray(data.control_contamination_alerts)) {
    throw new Error("Optional field 'control_contamination_alerts' must be a list.");
  }

  if (data.distance_matrices && typeof data.distance_matrices === 'object') {
    Object.entries(data.distance_matrices).forEach(([refName, rows]) => {
      if (!Array.isArray(rows)) {
        throw new Error(`Invalid distance_matrices for '${refName}'.`);
      }
      rows.forEach((row) => {
        if (!Array.isArray(row) || row.some((v) => !isNumOrNull(v))) {
          throw new Error(`Invalid distance entry in distance_matrices['${refName}'].`);
        }
      });
    });
  }
}

export function getReferencesList(report) {
  if (!report) return [];
  if (Array.isArray(report.references)) return report.references;
  if (report.reference) return [report.reference];
  return [];
}

export function getRunConfig(report) {
  return report?.run_config && typeof report.run_config === 'object' ? report.run_config : {};
}

export function getQcThresholds(report) {
  const raw = report?.run_config?.qc_thresholds;
  if (!raw || typeof raw !== 'object') return { ...DEFAULT_QC_THRESHOLDS };
  return {
    pass_depth: raw.pass_depth ?? DEFAULT_QC_THRESHOLDS.pass_depth,
    pass_breadth: raw.pass_breadth ?? DEFAULT_QC_THRESHOLDS.pass_breadth,
    pass_max_n: raw.pass_max_n ?? DEFAULT_QC_THRESHOLDS.pass_max_n,
    warn_depth: raw.warn_depth ?? DEFAULT_QC_THRESHOLDS.warn_depth,
    warn_breadth: raw.warn_breadth ?? DEFAULT_QC_THRESHOLDS.warn_breadth,
    warn_max_n: raw.warn_max_n ?? DEFAULT_QC_THRESHOLDS.warn_max_n,
  };
}

export function getSoftwareVersions(report) {
  return report?.software_versions && typeof report.software_versions === 'object'
    ? report.software_versions
    : {};
}

export function getContigCoverage(sample, refName) {
  if (!sample?.coverage) return {};
  if (refName && sample.coverage[refName]) return sample.coverage[refName];
  if (sample.coverage.mean_depth !== undefined) return sample.coverage;
  return {};
}

export function getContigConsensus(sample, refName) {
  if (!sample?.consensus) return {};
  if (refName && sample.consensus[refName]) return sample.consensus[refName];
  if (sample.consensus.sequence !== undefined) return sample.consensus;
  if (typeof sample.consensus === 'string') {
    return { sequence: sample.consensus, length: sample.consensus.length };
  }
  return {};
}

export function getEvalBreadth(sample, refName) {
  const cov = getContigCoverage(sample, refName);
  if (typeof cov.callable_breadth_min_cov === 'number') return cov.callable_breadth_min_cov;
  if (typeof cov.coverage_breadth_min_cov === 'number') return cov.coverage_breadth_min_cov;
  if (typeof cov.coverage_breadth_10x === 'number') return cov.coverage_breadth_10x;
  return 0;
}

export function getWholeBreadth(sample, refName) {
  const cov = getContigCoverage(sample, refName);
  if (typeof cov.coverage_breadth_min_cov === 'number') return cov.coverage_breadth_min_cov;
  if (typeof cov.coverage_breadth_10x === 'number') return cov.coverage_breadth_10x;
  return 0;
}

export function getEvalDepth(sample, refName) {
  const cov = getContigCoverage(sample, refName);
  if (typeof cov.callable_mean_depth === 'number') return cov.callable_mean_depth;
  if (typeof cov.mean_depth === 'number') return cov.mean_depth;
  return 0;
}

export function getEvalNRate(sample, refName) {
  const cons = getContigConsensus(sample, refName);
  if (typeof cons.internal_n_content === 'number') return cons.internal_n_content;
  if (typeof cons.n_content === 'number') return cons.n_content;
  return 0;
}

export function getMappedReads(sample, refName) {
  const cov = getContigCoverage(sample, refName);
  return typeof cov.mapped_reads === 'number' ? cov.mapped_reads : null;
}

export function getBestReference(sample, report) {
  const refs = getReferencesList(report);
  if (refs.length === 0) return null;
  if (sample?.primary_reference) {
    const exact = refs.find((r) => r.name === sample.primary_reference);
    if (exact) return exact;
  }
  if (refs.length === 1) return refs[0];

  let bestRef = refs[0];
  let bestBreadth = -1;
  let bestDepth = -1;
  refs.forEach((r) => {
    const br = getEvalBreadth(sample, r.name);
    const dp = getEvalDepth(sample, r.name);
    if (br > bestBreadth || (br === bestBreadth && dp > bestDepth)) {
      bestBreadth = br;
      bestDepth = dp;
      bestRef = r;
    }
  });
  return bestRef;
}

export function getSampleStatusForRef(sample, refName, report) {
  const cov = getContigCoverage(sample, refName);
  if (cov && VALID_QC_TIERS.has(cov.qc_status)) {
    return {
      status: cov.qc_status,
      reasons: Array.isArray(cov.qc_reasons) ? cov.qc_reasons : [],
      basis: cov.qc_basis || 'whole_contig',
      isV2: true,
    };
  }

  const t = getQcThresholds(report);
  const depth = getEvalDepth(sample, refName);
  const breadth = getEvalBreadth(sample, refName);
  const nRate = getEvalNRate(sample, refName);

  if (depth >= t.pass_depth && breadth >= t.pass_breadth && nRate <= t.pass_max_n) {
    return { status: 'PASS', reasons: ['meets_all_pass_thresholds'], basis: 'whole_contig', isV2: false };
  }
  const failReasons = [];
  if (depth < t.warn_depth) failReasons.push(`mean_depth_below_warn (${depth.toFixed(1)} < ${t.warn_depth})`);
  if (breadth < t.warn_breadth) failReasons.push(`breadth_below_warn (${breadth.toFixed(1)}% < ${t.warn_breadth}%)`);
  if (nRate > t.warn_max_n) failReasons.push(`n_rate_above_warn (${nRate.toFixed(1)}% > ${t.warn_max_n}%)`);
  if (failReasons.length > 0) {
    return { status: 'FAIL', reasons: failReasons, basis: 'whole_contig', isV2: false };
  }
  const warnReasons = [];
  if (depth < t.pass_depth) warnReasons.push(`mean_depth_below_pass (${depth.toFixed(1)} < ${t.pass_depth})`);
  if (breadth < t.pass_breadth) warnReasons.push(`breadth_below_pass (${breadth.toFixed(1)}% < ${t.pass_breadth}%)`);
  if (nRate > t.pass_max_n) warnReasons.push(`n_rate_above_pass (${nRate.toFixed(1)}% > ${t.pass_max_n}%)`);
  return { status: 'WARN', reasons: warnReasons, basis: 'whole_contig', isV2: false };
}

export function getSampleStatus(sample, report) {
  const bestRef = getBestReference(sample, report);
  if (sample && VALID_QC_TIERS.has(sample.qc_status)) {
    const cov = bestRef ? getContigCoverage(sample, bestRef.name) : {};
    return {
      status: sample.qc_status,
      reasons: Array.isArray(sample.qc_reasons) ? sample.qc_reasons : [],
      primaryReference: sample.primary_reference || bestRef?.name || null,
      basis: cov.qc_basis || 'whole_contig',
      isV2: true,
    };
  }
  if (!bestRef) {
    return {
      status: 'FAIL',
      reasons: ['no_reference_coverage'],
      primaryReference: null,
      basis: 'whole_contig',
      isV2: false,
    };
  }
  const res = getSampleStatusForRef(sample, bestRef.name, report);
  return {
    ...res,
    primaryReference: bestRef.name,
  };
}

export function getCoDetections(sample, report, minBreadth = 10.0) {
  const refs = getReferencesList(report);
  if (refs.length <= 1) return [];
  return refs.filter((r) => getEvalBreadth(sample, r.name) >= minBreadth).map((r) => r.name);
}

export function formatMetric(val, { decimals = 2, suffix = '', isRatioPercent = false } = {}) {
  if (val === null || val === undefined || typeof val === 'boolean') return 'N/A';
  const num = Number(val);
  if (Number.isNaN(num)) return 'N/A';
  const scaled = isRatioPercent && num <= 1.0 ? num * 100 : num;
  return `${scaled.toFixed(decimals)}${suffix}`;
}

export function computeStableReportId(runId, sampleId) {
  const input = `${runId || 'run'}::${sampleId || 'sample'}`;
  let hash = 0x811c9dc5;
  for (let i = 0; i < input.length; i++) {
    hash ^= input.charCodeAt(i);
    hash = Math.imul(hash, 0x01000193);
  }
  const hex = (hash >>> 0).toString(16).toUpperCase().padStart(8, '0').slice(0, 6);
  return `VMR-${sampleId || 'UNKNOWN'}-${hex}`;
}

function classifySingleAaLabel(aaChange, effect, status) {
  if (!aaChange) {
    if (status) {
      return { label: `AA unavailable (${status})`, kind: 'unavailable' };
    }
    return { label: '-', kind: 'none' };
  }
  if (aaChange === 'AA annotation unavailable') {
    return {
      label: `AA unavailable${status ? ` (${status})` : ''}`,
      kind: 'unavailable',
    };
  }
  if (
    aaChange === 'Indel' ||
    aaChange.startsWith('In-frame ') ||
    aaChange.startsWith('Frameshift ') ||
    aaChange.startsWith('MNP ')
  ) {
    const isFrameshift = aaChange.startsWith('Frameshift ') || (effect && effect.includes('frameshift'));
    return { label: aaChange, kind: isFrameshift ? 'frameshift' : 'indel' };
  }
  if (aaChange.includes('(syn)') || effect === 'synonymous') {
    return {
      label: `${aaChange.replace(' (syn)', '')} (syn)`,
      kind: 'synonymous',
    };
  }
  const formatted = aaChange
    .split('/')
    .map((part) => (part.startsWith('p.') ? part : `p.${part}`))
    .join('/');
  return { label: formatted, kind: effect === 'nonsense' ? 'nonsense' : 'missense' };
}

export function formatConsequences(variant) {
  if (!variant) return [];
  if (Array.isArray(variant.consequences) && variant.consequences.length > 0) {
    return variant.consequences.map((c) => {
      const { label, kind } = classifySingleAaLabel(c.aa_change, c.effect, c.status);
      return {
        gene: c.gene || variant.gene || 'Unknown',
        proteinId: c.protein_id || null,
        product: c.product || null,
        aaChange: c.aa_change || '',
        effect: c.effect || 'unknown',
        status: c.status || null,
        label,
        kind,
      };
    });
  }

  if (!variant.gene || variant.gene === 'Intergenic') {
    return [];
  }

  const { label, kind } = classifySingleAaLabel(variant.aa_change, null, variant.status);
  return [
    {
      gene: variant.gene,
      proteinId: null,
      product: null,
      aaChange: variant.aa_change || '',
      effect: 'unknown',
      status: variant.status || null,
      label,
      kind,
    },
  ];
}

/**
 * Collapses duplicate consequence records (e.g. overlapping ORF1ab/ORF1a isoforms)
 * sharing the exact same AA label and effect kind while preserving gene attribution.
 */
export function deduplicateConsequences(consequences) {
  if (!Array.isArray(consequences) || consequences.length === 0) return [];
  const grouped = new Map();
  consequences.forEach((c) => {
    const key = `${c.kind || 'unknown'}::${c.label || ''}`;
    if (!grouped.has(key)) {
      grouped.set(key, {
        ...c,
        genes: c.gene ? [c.gene] : [],
        products: c.product ? [c.product] : [],
      });
    } else {
      const existing = grouped.get(key);
      if (c.gene && !existing.genes.includes(c.gene)) {
        existing.genes.push(c.gene);
      }
      if (c.product && !existing.products.includes(c.product)) {
        existing.products.push(c.product);
      }
    }
  });
  return [...grouped.values()].map((item) => ({
    ...item,
    gene: item.genes.length > 0 ? item.genes.join('/') : item.gene || 'Unknown',
    tooltip: [item.genes.join('/'), ...item.products, item.status, item.effect].filter(Boolean).join(' · '),
  }));
}

/**
 * Formats sequencing depth values consistently across overview tables, tooltips, and reports.
 */
export function formatDepth(val, { decimals = 1 } = {}) {
  if (val === null || val === undefined || typeof val === 'boolean') return 'N/A';
  const num = Number(val);
  if (Number.isNaN(num)) return 'N/A';
  return `${num.toLocaleString(undefined, {
    minimumFractionDigits: decimals,
    maximumFractionDigits: decimals,
  })}x`;
}

/**
 * Strips the leading (or POS-1 right-anchored) VCF anchor base for BLAST/Geneious-ready sequence extraction.
 * Distinguishes pure deletions, pure insertions (left- or right-anchored), and complex delins replacements.
 */
function stripVcfAnchor(ref, alt) {
  if (!ref || !alt) {
    return { refSeq: ref || '', altSeq: alt || '', anchorSide: null, isPureDel: false, isPureIns: false };
  }
  if (alt.length < ref.length && ref.startsWith(alt)) {
    return { refSeq: ref.slice(alt.length), altSeq: '', anchorSide: 'left', isPureDel: true, isPureIns: false };
  }
  if (alt.length < ref.length && ref.endsWith(alt)) {
    return {
      refSeq: ref.slice(0, ref.length - alt.length),
      altSeq: '',
      anchorSide: 'right',
      isPureDel: true,
      isPureIns: false,
    };
  }
  if (ref.length < alt.length && alt.startsWith(ref)) {
    return { refSeq: '', altSeq: alt.slice(ref.length), anchorSide: 'left', isPureDel: false, isPureIns: true };
  }
  if (ref.length < alt.length && alt.endsWith(ref)) {
    return {
      refSeq: '',
      altSeq: alt.slice(0, alt.length - ref.length),
      anchorSide: 'right',
      isPureDel: false,
      isPureIns: true,
    };
  }
  if (ref.length > 1 && alt.length > 1 && ref[0] === alt[0]) {
    return { refSeq: ref.slice(1), altSeq: alt.slice(1), anchorSide: 'left', isPureDel: false, isPureIns: false };
  }
  return { refSeq: ref, altSeq: alt, anchorSide: null, isPureDel: false, isPureIns: false };
}

/**
 * Formats multi-base indels and complex delins compactly (>= 8 bp by default, e.g.
 * `3408_3895del (-488 bp)`, `5179_5180ins (+39 bp)`) with anchor-stripped sequence
 * payloads and a <=16-char preview stub for insertions only.
 */
export function formatVariantAllele(variant, { compact = false, threshold = 8 } = {}) {
  if (!variant) {
    return {
      isLarge: false,
      kind: 'short',
      label: '',
      compactLabel: '',
      detail: '',
      sequence: '',
      sequenceLabel: '',
      stub: null,
    };
  }
  const ref = String(variant.ref || '');
  const alt = String(variant.alt || '');
  const pos = Number(variant.position) || 0;
  const fullDetail = `${ref} > ${alt}`;
  const parsed = stripVcfAnchor(ref, alt);

  if (parsed.isPureDel && ref.length - alt.length >= threshold) {
    const delLen = ref.length - alt.length;
    const defaultStart = parsed.anchorSide === 'right' ? pos : pos + alt.length;
    const defaultEnd = parsed.anchorSide === 'right' ? pos + delLen - 1 : pos + ref.length - 1;
    const delStart = variant.del_start ?? defaultStart;
    const delEnd = variant.del_end ?? defaultEnd;
    return {
      isLarge: true,
      kind: 'del',
      delStart,
      delEnd,
      length: delLen,
      label: compact ? `${delStart}_${delEnd}del` : `${delStart}_${delEnd}del (-${delLen} bp)`,
      compactLabel: `${delStart}_${delEnd}del (-${delLen} bp)`,
      detail: fullDetail,
      sequence: parsed.refSeq,
      sequenceLabel: `Deleted sequence (5′→3′, ${parsed.refSeq.length} bp)`,
      stub: null,
    };
  }

  if (parsed.isPureIns && alt.length - ref.length >= threshold) {
    const insLen = alt.length - ref.length;
    const altSeq = parsed.altSeq;
    const stub = altSeq.length <= 16 ? altSeq : `${altSeq.slice(0, 6)}…${altSeq.slice(-6)}`;
    const spanLabel =
      parsed.anchorSide === 'right' ? `${Math.max(0, pos - 1)}_${pos}ins` : `${pos}_${pos + 1}ins`;
    return {
      isLarge: true,
      kind: 'ins',
      length: insLen,
      label: compact ? `${pos}ins+${insLen}bp` : `${spanLabel} (+${insLen} bp)`,
      compactLabel: `${pos}ins (+${insLen} bp)`,
      detail: fullDetail,
      sequence: altSeq,
      sequenceLabel: `Inserted sequence (5′→3′, ${altSeq.length} bp)`,
      stub,
    };
  }

  if (!parsed.isPureDel && !parsed.isPureIns && ref.length > 1 && alt.length > 1 && Math.max(ref.length, alt.length) >= threshold) {
    const endPos = pos + Math.max(1, ref.length) - 1;
    return {
      isLarge: true,
      kind: 'delins',
      length: Math.max(ref.length, alt.length),
      label: compact ? `${pos}_${endPos}delins` : `${pos}_${endPos}delins (${ref.length}→${alt.length} bp)`,
      compactLabel: `${pos}_${endPos}delins`,
      detail: fullDetail,
      sequence: parsed.altSeq || parsed.refSeq,
      refSequence: parsed.refSeq,
      altSequence: parsed.altSeq,
      sequenceLabel: `Replacement sequence (5′→3′, ${parsed.refSeq.length}→${parsed.altSeq.length} bp)`,
      stub: null,
    };
  }

  return {
    isLarge: false,
    kind: 'short',
    label: fullDetail,
    compactLabel: `${ref}${pos}${alt}`,
    detail: fullDetail,
    sequence: '',
    sequenceLabel: '',
    stub: null,
  };
}

function filterByRef(items, refName) {
  if (!Array.isArray(items)) return [];
  if (!refName) return items;
  return items.filter((item) => !item.reference || item.reference === refName);
}

export function getConsensusLargeIndels(sample, refName) {
  if (!sample) return [];
  if (Array.isArray(sample.consensus_large_indels) && sample.consensus_large_indels.length > 0) {
    return filterByRef(sample.consensus_large_indels, refName);
  }
  // Graceful fallback for v2.0.0 reports containing large consensus deletions in variants[]
  const fallback = (sample.variants || [])
    .filter((v) => {
      if (refName && v.reference && v.reference !== refName) return false;
      const isCons = v.is_consensus !== undefined ? Boolean(v.is_consensus) : (v.frequency || 0) >= 0.5;
      return isCons && typeof v.ref === 'string' && typeof v.alt === 'string' && v.ref.length - v.alt.length >= 35;
    })
    .map((v) => ({
      svtype: 'DEL',
      reference: v.reference || refName || '',
      position: v.position,
      del_start: v.del_start ?? v.position + v.alt.length,
      del_end: v.del_end ?? v.position + v.ref.length - 1,
      length: v.ref.length - v.alt.length,
      af: v.frequency,
      depth: v.depth,
      caller: v.caller || 'vcf',
      near_primer: Boolean(v.near_primer),
    }));
  return fallback;
}

export function getDiJunctions(sample, refName) {
  return filterByRef(sample?.di_junctions, refName);
}

export function getAmbiguousIndelRegions(sample, refName) {
  return filterByRef(sample?.ambiguous_indel_regions, refName);
}

export function getOrphanClipWarnings(sample, refName) {
  return filterByRef(sample?.orphan_clip_warnings, refName);
}

export function getTandemDuplications(sample, refName) {
  return filterByRef(sample?.tandem_duplications, refName);
}

export function getAmbiguousMaskIntervals(sample, refName) {
  return filterByRef(sample?.ambiguous_mask_intervals, refName);
}

export function getAmbiguousNCount(sample, refName) {
  const cons = getContigConsensus(sample, refName);
  if (typeof cons.ambiguous_n_count === 'number') return cons.ambiguous_n_count;
  const cov = getContigCoverage(sample, refName);
  if (typeof cov.ambiguous_n_count === 'number') return cov.ambiguous_n_count;
  return 0;
}

export function isControlSample(sample) {
  return Boolean(sample?.is_control);
}

export function getControlType(sample) {
  if (!sample?.is_control) return null;
  return sample.control_type === 'positive_control' ? 'positive_control' : 'negative_control';
}

export function getControlContaminationAlerts(report) {
  if (Array.isArray(report?.control_contamination_alerts)) {
    return report.control_contamination_alerts;
  }
  return (report?.samples || [])
    .filter((s) => s?.is_control && s?.control_type !== 'positive_control' && s?.control_status === 'CONTAMINATION_ALERT')
    .map((s) => ({
      sample_id: s.sample_id,
      primary_reference: s.primary_reference || null,
      triggering_reference: s.primary_reference || null,
      mapped_reads: getMappedReads(s, s.primary_reference) ?? 0,
      callable_mean_depth: getEvalDepth(s, s.primary_reference),
      callable_breadth_min_cov: getEvalBreadth(s, s.primary_reference),
      reasons: (s.qc_reasons || []).filter((r) => r !== 'CONTAMINATION_ALERT'),
    }));
}
