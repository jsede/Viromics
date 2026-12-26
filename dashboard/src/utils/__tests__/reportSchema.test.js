import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import {
  computeStableReportId,
  deduplicateConsequences,
  formatConsequences,
  formatDepth,
  formatMetric,
  formatVariantAllele,
  getAmbiguousIndelRegions,
  getAmbiguousMaskIntervals,
  getAmbiguousNCount,
  getBestReference,
  getConsensusLargeIndels,
  getControlContaminationAlerts,
  getControlType,
  getDiJunctions,
  getMappedReads,
  getOrphanClipWarnings,
  getSampleStatus,
  getTandemDuplications,
  isControlSample,
  validateUploadJSON,
} from '../reportSchema.js';

describe('reportSchema v2 validation & v1 fallback', () => {
  it('validates v2 report with nullable ONT duplication_rate and null distances', () => {
    const v2Report = {
      schema_version: '2.0.0',
      run_id: 'ont_run_1',
      min_coverage_threshold: 50,
      run_config: {
        platform: 'ont',
        min_coverage: 50,
        min_freq: 0.5,
        qc_thresholds: {
          pass_depth: 100,
          pass_breadth: 95,
          pass_max_n: 5,
          warn_depth: 25,
          warn_breadth: 80,
          warn_max_n: 10,
        },
      },
      references: [{ name: 'FIPV_NC_002306', length: 434, sequence: 'A'.repeat(434) }],
      distance_matrices: {
        FIPV_NC_002306: [
          [0, null],
          [null, 0],
        ],
      },
      samples: [
        {
          sample_id: 'barcode01',
          qc_status: 'PASS',
          qc_reasons: ['meets_all_pass_thresholds'],
          primary_reference: 'FIPV_NC_002306',
          qc: {
            raw_reads: 1000,
            raw_bases: 400000,
            trimmed_reads: 980,
            trimmed_bases: 390000,
            q30_rate_raw: 0.52,
            q30_rate_trimmed: 0.56,
            duplication_rate: null,
          },
          coverage: {
            FIPV_NC_002306: {
              mean_depth: 800,
              callable_mean_depth: 880,
              coverage_breadth_min_cov: 90.55,
              callable_breadth_min_cov: 100.0,
              mapped_reads: 900,
              qc_status: 'PASS',
              qc_reasons: ['meets_all_pass_thresholds'],
              qc_basis: 'primer_bed',
              coverage_profile: [{ pos: 1, depth: 0 }],
            },
          },
          consensus: {
            FIPV_NC_002306: {
              length: 434,
              gc_content: 44.0,
              n_content: 9.45,
              internal_n_content: 0.0,
              sequence: 'N'.repeat(21) + 'A'.repeat(393) + 'N'.repeat(20),
            },
          },
        },
        {
          sample_id: 'NTC',
          qc_status: 'FAIL',
          qc_reasons: ['callable_breadth_below_warn'],
          primary_reference: 'FIPV_NC_002306',
          qc: {
            raw_reads: 10,
            raw_bases: 3000,
            trimmed_reads: 5,
            trimmed_bases: 1500,
            q30_rate_raw: 0.2,
            q30_rate_trimmed: 0.3,
            duplication_rate: null,
          },
          coverage: {
            FIPV_NC_002306: {
              mean_depth: 0,
              callable_mean_depth: 0,
              coverage_breadth_min_cov: 0,
              callable_breadth_min_cov: 0,
              mapped_reads: 0,
              qc_status: 'FAIL',
              qc_reasons: ['callable_breadth_below_warn'],
              qc_basis: 'primer_bed',
              coverage_profile: [{ pos: 1, depth: 0 }],
            },
          },
          consensus: {
            FIPV_NC_002306: {
              length: 434,
              gc_content: 0,
              n_content: 100,
              internal_n_content: 100,
              sequence: 'N'.repeat(434),
            },
          },
        },
      ],
    };

    expect(() => validateUploadJSON(v2Report)).not.toThrow();
    expect(getSampleStatus(v2Report.samples[0], v2Report).status).toBe('PASS');
    expect(getSampleStatus(v2Report.samples[0], v2Report).isV2).toBe(true);
    expect(getBestReference(v2Report.samples[0], v2Report).name).toBe('FIPV_NC_002306');
    expect(formatMetric(v2Report.samples[0].qc.duplication_rate, { decimals: 1, suffix: '%', isRatioPercent: true })).toBe('N/A');
    expect(formatMetric(v2Report.samples[0].qc.q30_rate_trimmed, { decimals: 1, suffix: '%', isRatioPercent: true })).toBe('56.0%');
  });

  it('falls back cleanly on legacy v1 report without overriding v2 fields', () => {
    const v1Report = {
      run_id: 'legacy_v1',
      min_coverage_threshold: 10,
      references: [{ name: 'SARS2', length: 29903, sequence: 'A'.repeat(100) }],
      samples: [
        {
          sample_id: 'S1',
          qc: {
            raw_reads: 1000,
            raw_bases: 150000,
            trimmed_reads: 950,
            trimmed_bases: 140000,
            q30_rate_raw: 0.9,
            q30_rate_trimmed: 0.92,
            duplication_rate: 0.05,
          },
          coverage: {
            SARS2: {
              mean_depth: 120,
              coverage_breadth_10x: 96.0,
              coverage_profile: [{ pos: 1, depth: 120 }],
            },
          },
          consensus: {
            SARS2: { length: 29903, gc_content: 38.0, n_content: 2.0, sequence: 'A'.repeat(100) },
          },
        },
      ],
    };

    expect(() => validateUploadJSON(v1Report)).not.toThrow();
    const st = getSampleStatus(v1Report.samples[0], v1Report);
    expect(st.status).toBe('PASS');
    expect(st.isV2).toBe(false);
    expect(getMappedReads(v1Report.samples[0], 'SARS2')).toBeNull();
  });

  it('formats overlapping consequences cleanly without p.AA annotation unavailable', () => {
    const variant = {
      gene: 'ORF1ab/ORF1a',
      aa_change: 'S135R',
      consequences: [
        { gene: 'ORF1ab', aa_change: 'AA annotation unavailable', effect: 'unknown', status: 'unsupported_programmed_frameshift' },
        { gene: 'ORF1a', aa_change: 'S135R', effect: 'missense', status: null },
        { gene: 'S', aa_change: 'In-frame del (3 aa)', effect: 'inframe_deletion', status: null },
      ],
    };
    const formatted = formatConsequences(variant);
    expect(formatted[0].label).toBe('AA unavailable (unsupported_programmed_frameshift)');
    expect(formatted[0].kind).toBe('unavailable');
    expect(formatted[1].label).toBe('p.S135R');
    expect(formatted[2].label).toBe('In-frame del (3 aa)');
    expect(formatted[2].kind).toBe('indel');
  });

  it('produces deterministic report IDs and validates bundled mock_run_report.json', () => {
    const id1 = computeStableReportId('runA', 'Sample01');
    const id2 = computeStableReportId('runA', 'Sample01');
    const id3 = computeStableReportId('runB', 'Sample01');
    expect(id1).toBe(id2);
    expect(id1).not.toBe(id3);

    const mockPath = path.resolve(process.cwd(), 'public/mock_run_report.json');
    const mockData = JSON.parse(fs.readFileSync(mockPath, 'utf-8'));
    expect(() => validateUploadJSON(mockData)).not.toThrow();
  });

  it('deduplicates overlapping identical protein consequences and formats depths uniformly', () => {
    const dedup = deduplicateConsequences([
      { gene: 'ORF1ab', product: 'ORF1ab polyprotein', effect: 'missense', status: null, label: 'p.K47R', kind: 'missense' },
      { gene: 'ORF1a', product: 'ORF1a polyprotein', effect: 'missense', status: null, label: 'p.K47R', kind: 'missense' },
      { gene: 'ORF1ab', product: 'ORF1ab polyprotein', effect: 'unknown', status: 'unsupported_programmed_frameshift', label: 'AA unavailable', kind: 'unavailable' },
    ]);
    expect(dedup).toHaveLength(2);
    expect(dedup[0].gene).toBe('ORF1ab/ORF1a');
    expect(dedup[0].label).toBe('p.K47R');
    expect(dedup[1].kind).toBe('unavailable');

    expect(formatDepth(884.18)).toBe('884.2x');
    expect(formatDepth(950.5)).toBe('950.5x');
    expect(formatDepth(null)).toBe('N/A');
  });

  it('formats large indels and complex delins cleanly (>= 8 bp) with anchor-stripped sequences and insertion stubs', () => {
    const largeDel = {
      reference: 'RRV',
      position: 11370,
      ref: 'A' + 'C'.repeat(154),
      alt: 'A',
      del_start: 11371,
      del_end: 11524,
      is_consensus: true,
      frequency: 0.995,
      depth: 1200,
    };
    const fmt = formatVariantAllele(largeDel);
    expect(fmt.isLarge).toBe(true);
    expect(fmt.kind).toBe('del');
    expect(fmt.label).toBe('11371_11524del (-154 bp)');
    expect(fmt.sequence).toBe('C'.repeat(154));
    expect(fmt.stub).toBeNull();
    expect(formatVariantAllele(largeDel, { compact: true }).label).toBe('11371_11524del');

    // 8-bp boundary deletion collapses; 7-bp deletion stays inline
    const del8 = formatVariantAllele({ position: 100, ref: 'A' + 'G'.repeat(8), alt: 'A' });
    expect(del8.isLarge).toBe(true);
    expect(del8.label).toBe('101_108del (-8 bp)');
    expect(del8.sequence).toBe('G'.repeat(8));

    const del7 = formatVariantAllele({ position: 100, ref: 'A' + 'G'.repeat(7), alt: 'A' });
    expect(del7.isLarge).toBe(false);
    expect(del7.label).toBe('AGGGGGGG > A');

    // Insertion >= 8 bp gets anchor-stripped sequence + <=16-char stub
    const ins39 = formatVariantAllele({
      position: 5179,
      ref: 'T',
      alt: 'TAAGCGAGTATGCAACCCCAATACCAGCACCGCACGCAGC',
    });
    expect(ins39.isLarge).toBe(true);
    expect(ins39.kind).toBe('ins');
    expect(ins39.label).toBe('5179_5180ins (+39 bp)');
    expect(ins39.sequence).toBe('AAGCGAGTATGCAACCCCAATACCAGCACCGCACGCAGC');
    expect(ins39.stub).toBe('AAGCGA…CGCAGC');
    expect(ins39.stub.length).toBeLessThanOrEqual(16);

    // Complex delins with max(ref, alt) >= 8 (even when net diff < 8) collapses safely
    const delins = formatVariantAllele({
      position: 200,
      ref: 'ATGCGATCGATC',
      alt: 'ACGTACGTAC',
    });
    expect(delins.isLarge).toBe(true);
    expect(delins.kind).toBe('delins');
    expect(delins.label).toBe('200_211delins (12→10 bp)');
    expect(delins.refSequence).toBe('TGCGATCGATC');
    expect(delins.altSequence).toBe('CGTACGTAC');
    expect(delins.stub).toBeNull();

    const snp = { position: 500, ref: 'A', alt: 'G' };
    expect(formatVariantAllele(snp).isLarge).toBe(false);
    expect(formatVariantAllele(snp).label).toBe('A > G');

    const sampleWithFallback = { sample_id: 'S1', variants: [largeDel] };
    expect(getConsensusLargeIndels(sampleWithFallback, 'RRV')).toHaveLength(1);
    expect(getConsensusLargeIndels(sampleWithFallback, 'RRV')[0].svtype).toBe('DEL');
    expect(getDiJunctions(sampleWithFallback, 'RRV')).toEqual([]);
    expect(getAmbiguousIndelRegions(sampleWithFallback, 'RRV')).toEqual([]);
    expect(getOrphanClipWarnings(sampleWithFallback, 'RRV')).toEqual([]);
    expect(getTandemDuplications(sampleWithFallback, 'RRV')).toEqual([]);

    const sampleWithTranslocation = {
      sample_id: 'RRV116',
      consensus_large_indels: [
        { svtype: 'INS', reference: 'RRV', position: 5179, del_start: 5179, del_end: 5179, length: 39, af: 0.9317, depth: 2137 },
        { svtype: 'DEL', reference: 'RRV', position: 5376, del_start: 5377, del_end: 5415, length: 39, af: 0.8862, depth: 378 },
      ],
      tandem_duplications: [
        { reference: 'RRV', start: 5180, end: 5415, length: 236, supporting_reads: 1020, explained_by_translocation: true },
      ],
    };
    expect(getConsensusLargeIndels(sampleWithTranslocation, 'RRV')).toHaveLength(2);
    expect(getTandemDuplications(sampleWithTranslocation, 'RRV')[0].explained_by_translocation).toBe(true);
  });

  it('extracts NTC control contamination alerts and ambiguity N-mask counts cleanly', () => {
    const report = {
      control_contamination_alerts: [
        { sample_id: 'NTC_1', primary_reference: 'REF1', mapped_reads: 800, reasons: ['ntc_mapped_reads_above_ceiling'] },
      ],
      samples: [
        {
          sample_id: 'NTC_1',
          is_control: true,
          control_status: 'CONTAMINATION_ALERT',
          qc_status: 'FAIL',
          qc_reasons: ['CONTAMINATION_ALERT', 'ntc_mapped_reads_above_ceiling'],
          ambiguous_mask_intervals: [{ reference: 'REF1', start: 50, end: 52 }],
          consensus: { REF1: { ambiguous_n_count: 3 } },
          coverage: { REF1: { ambiguous_n_count: 3 } },
        },
        {
          sample_id: 'Clin1',
          is_control: false,
          control_status: null,
          qc_status: 'PASS',
        },
      ],
    };
    expect(isControlSample(report.samples[0])).toBe(true);
    expect(isControlSample(report.samples[1])).toBe(false);
    expect(getControlContaminationAlerts(report)).toHaveLength(1);
    expect(getAmbiguousMaskIntervals(report.samples[0], 'REF1')).toHaveLength(1);
    expect(getAmbiguousNCount(report.samples[0], 'REF1')).toBe(3);
  });

  it('validates complete schema v2.1.0 reports with additive indel, ambiguity, and NTC fields', () => {
    const v21Report = {
      schema_version: '2.1.0',
      run_id: 'rrv_v21_run',
      min_coverage_threshold: 10,
      run_config: {
        platform: 'illumina',
        min_coverage: 10,
        min_freq: 0.2,
        trim_terminal_ns: true,
        qc_thresholds: {
          pass_depth: 100,
          pass_breadth: 95,
          pass_max_n: 5,
          warn_depth: 25,
          warn_breadth: 80,
          warn_max_n: 10,
          ntc_max_breadth: 5.0,
          ntc_max_depth: 5.0,
          ntc_max_mapped_reads: 500,
        },
      },
      references: [{ name: 'MW321525.1', length: 11893, sequence: 'A'.repeat(100) }],
      control_contamination_alerts: [],
      distance_matrices: {
        'MW321525.1': [
          [0, null],
          [null, 0],
        ],
      },
      samples: [
        {
          sample_id: 'RRV115',
          is_control: false,
          control_status: null,
          qc_status: 'PASS',
          qc_reasons: ['meets_all_pass_thresholds'],
          primary_reference: 'MW321525.1',
          qc: {
            raw_reads: 50000,
            raw_bases: 7500000,
            trimmed_reads: 49000,
            trimmed_bases: 7300000,
            q30_rate_raw: 0.94,
            q30_rate_trimmed: 0.96,
            duplication_rate: 0.12,
          },
          coverage: {
            'MW321525.1': {
              mean_depth: 3500,
              callable_mean_depth: 3550,
              coverage_breadth_min_cov: 98.9,
              callable_breadth_min_cov: 100.0,
              mapped_reads: 48500,
              ambiguous_n_count: 25,
              qc_status: 'PASS',
              qc_reasons: ['meets_all_pass_thresholds'],
              qc_basis: 'primer_bed',
              coverage_profile: [{ pos: 1, depth: 0 }],
            },
          },
          consensus: {
            'MW321525.1': {
              length: 11765,
              gc_content: 51.2,
              n_content: 0.21,
              internal_n_content: 0.21,
              ambiguous_n_count: 25,
              omitted_unmapped: false,
              sequence: 'A'.repeat(100),
            },
          },
          consensus_large_indels: [],
          di_junctions: [],
          ambiguous_indel_regions: [
            { reference: 'MW321525.1', start: 5340, end: 5416, combined_af: 0.6814, competing_deletions: [] },
          ],
          ambiguous_mask_intervals: [{ reference: 'MW321525.1', start: 5381, end: 5405 }],
          orphan_clip_warnings: [],
          tandem_duplications: [],
        },
        {
          sample_id: 'NTC',
          is_control: true,
          control_status: 'CLEAN',
          qc_status: 'PASS',
          qc_reasons: ['clean_negative_control'],
          primary_reference: 'MW321525.1',
          qc: {
            raw_reads: 0,
            raw_bases: 0,
            trimmed_reads: 0,
            trimmed_bases: 0,
            q30_rate_raw: 0.0,
            q30_rate_trimmed: 0.0,
            duplication_rate: 0.0,
          },
          coverage: {
            'MW321525.1': {
              mean_depth: 0,
              callable_mean_depth: 0,
              coverage_breadth_min_cov: 0,
              callable_breadth_min_cov: 0,
              mapped_reads: 0,
              ambiguous_n_count: 0,
              qc_status: 'PASS',
              qc_reasons: ['clean_negative_control'],
              qc_basis: 'primer_bed',
              coverage_profile: [{ pos: 1, depth: 0 }],
            },
          },
          consensus: {
            'MW321525.1': {
              length: 0,
              gc_content: 0.0,
              n_content: 100.0,
              internal_n_content: 100.0,
              ambiguous_n_count: 0,
              omitted_unmapped: true,
              sequence: '',
            },
          },
        },
      ],
    };

    expect(() => validateUploadJSON(v21Report)).not.toThrow();
    expect(getSampleStatus(v21Report.samples[0], v21Report).status).toBe('PASS');
    expect(getSampleStatus(v21Report.samples[1], v21Report).status).toBe('PASS');
    expect(isControlSample(v21Report.samples[1])).toBe(true);
    expect(getControlContaminationAlerts(v21Report)).toEqual([]);
    expect(getAmbiguousNCount(v21Report.samples[0], 'MW321525.1')).toBe(25);
  });

  it('handles POS 1 right-anchored indels, complex delins, and 3-way control types (Astra C7 & B5)', () => {
    // POS 1 right-anchored insertion: A -> TTTTTTTTA must strip trailing right anchor 'A'
    const pos1Ins = formatVariantAllele({ position: 1, ref: 'A', alt: 'TTTTTTTTA' });
    expect(pos1Ins.isLarge).toBe(true);
    expect(pos1Ins.kind).toBe('ins');
    expect(pos1Ins.length).toBe(8);
    expect(pos1Ins.sequence).toBe('TTTTTTTT');
    expect(pos1Ins.label).toBe('0_1ins (+8 bp)');

    // POS 1 right-anchored deletion: TTTTTTTTA -> A
    const pos1Del = formatVariantAllele({ position: 1, ref: 'TTTTTTTTA', alt: 'A' });
    expect(pos1Del.isLarge).toBe(true);
    expect(pos1Del.kind).toBe('del');
    expect(pos1Del.length).toBe(8);
    expect(pos1Del.sequence).toBe('TTTTTTTT');
    expect(pos1Del.delStart).toBe(1);
    expect(pos1Del.delEnd).toBe(8);

    // Complex delins (ref ACGTACGTACGTAC, alt AGG) must NOT be mislabeled as a pure deletion
    const complexDelins = formatVariantAllele({ position: 100, ref: 'ACGTACGTACGTAC', alt: 'AGG' });
    expect(complexDelins.isLarge).toBe(true);
    expect(complexDelins.kind).toBe('delins');
    expect(complexDelins.label).toBe('100_113delins (14→3 bp)');
    expect(complexDelins.refSequence).toBe('CGTACGTACGTAC');
    expect(complexDelins.altSequence).toBe('GG');

    // 3-way control type helper & contamination alert exclusion for positive controls
    expect(getControlType({ is_control: false })).toBeNull();
    expect(getControlType({ is_control: true })).toBe('negative_control');
    expect(getControlType({ is_control: true, control_type: 'negative_control' })).toBe('negative_control');
    expect(getControlType({ is_control: true, control_type: 'positive_control' })).toBe('positive_control');

    const fallbackAlerts = getControlContaminationAlerts({
      samples: [
        { sample_id: 'POS_1', is_control: true, control_type: 'positive_control', control_status: 'CONTAMINATION_ALERT', qc_reasons: [] },
        { sample_id: 'NTC_1', is_control: true, control_type: 'negative_control', control_status: 'CONTAMINATION_ALERT', primary_reference: 'RefB', qc_reasons: ['ntc_depth_above_ceiling'], coverage: { RefB: { mapped_reads: 200, callable_mean_depth: 12, callable_breadth_min_cov: 3 } } },
      ],
    });
    expect(fallbackAlerts).toHaveLength(1);
    expect(fallbackAlerts[0].sample_id).toBe('NTC_1');
    expect(fallbackAlerts[0].triggering_reference).toBe('RefB');
  });
});
