import React, { useMemo, useRef, useState } from 'react';
import {
  AreaChart,
  Area,
  XAxis,
  YAxis,
  CartesianGrid,
  Tooltip,
  ResponsiveContainer,
  Brush,
  ReferenceLine,
  ReferenceArea,
} from 'recharts';
import { AlertCircle, AlertTriangle, Download, Scissors } from 'lucide-react';
import { getInternalDropoutIntervals } from '../utils/intervals';
import { serializeSvgElement, triggerBrowserDownload } from '../utils/exporters';
import { computeLogScaleConfig, formatDepthAxisTick } from '../utils/chartUtils';
import { formatDepth } from '../utils/reportSchema';

const CustomTooltip = ({ active, payload, label, minCoverageThreshold = 10, consensusLargeIndels = [] }) => {
  if (active && payload && payload.length) {
    const data = payload[0].payload;
    const depth = data.depth;
    const pos = Number(label) || 0;
    const matchingDel = (consensusLargeIndels || []).find(
      (d) => (d.svtype || 'DEL').toUpperCase() !== 'INS' && pos >= d.del_start && pos <= d.del_end
    );
    const matchingIns = !matchingDel
      ? (consensusLargeIndels || []).find(
          (d) => (d.svtype || 'DEL').toUpperCase() === 'INS' && Math.abs(pos - d.position) <= 5
        )
      : null;

    let qualityLabel = 'FAIL';
    let badgeClass = 'bg-[#FCEEEB] text-[#A62C22] border-[#EBBDB8]';
    let depthClass = 'text-[#A62C22]';
    if (matchingDel) {
      qualityLabel = 'CONSENSUS DEL';
      badgeClass = 'bg-[#EAF3F5] text-[#0B4654] border-[#B9D6DD]';
      depthClass = 'text-[#0F5C6E]';
    } else if (matchingIns) {
      qualityLabel = 'CONSENSUS INS';
      badgeClass = 'bg-[#EAF3F5] text-[#0B4654] border-[#B9D6DD]';
      depthClass = 'text-[#0F5C6E]';
    } else if (depth >= minCoverageThreshold) {
      qualityLabel = 'PASS';
      badgeClass = 'bg-[#ECF7F2] text-[#16654A] border-[#B5DFCE]';
      depthClass = 'text-[#16654A]';
    } else if (depth >= Math.max(1, Math.round(minCoverageThreshold * 0.25))) {
      qualityLabel = 'WARN';
      badgeClass = 'bg-[#FDF6E7] text-[#8C5308] border-[#EBD29B]';
      depthClass = 'text-[#8C5308]';
    }

    return (
      <div className="bg-white border border-[#CBD2D9] p-3 rounded-[6px] shadow-tooltip text-left select-text font-mono tabular-nums leading-relaxed max-w-xs">
        <div className="font-semibold text-[#111827] border-b border-[#E2E6EA] pb-1.5 mb-1.5 text-[11px] flex justify-between items-center gap-4">
          <span className="font-sans">Genomic Position</span>
          <span className={`text-[10px] px-1.5 py-0.5 rounded-[4px] border font-semibold ${badgeClass}`}>
            {qualityLabel}
          </span>
        </div>
        <div className="space-y-1 text-[11px] text-[#4B5563]">
          <p>
            Position: <span className="text-[#111827] font-semibold">{label ? label.toLocaleString() : 0} bp</span>
          </p>
          <p>
            Depth: <span className={`${depthClass} font-semibold`}>{formatDepth(depth, { decimals: 0 })}</span>
          </p>
          {matchingDel && (
            <p className="text-[#0B4654] pt-0.5 border-t border-[#E2E6EA]">
              Deletion: {matchingDel.del_start.toLocaleString()}–{matchingDel.del_end.toLocaleString()} ({matchingDel.length} bp,{' '}
              {(matchingDel.af * 100).toFixed(1)}% AF)
            </p>
          )}
          {matchingIns && (
            <p className="text-[#0B4654] pt-0.5 border-t border-[#E2E6EA]">
              Insertion: {matchingIns.position.toLocaleString()} bp (+{matchingIns.length} bp,{' '}
              {(matchingIns.af * 100).toFixed(1)}% AF)
            </p>
          )}
        </div>
      </div>
    );
  }
  return null;
};

export default function CoverageChart({
  coverageData,
  minCoverageThreshold = 10,
  lowCoverageIntervals = null,
  callableTargetIntervals = null,
  consensusLargeIndels = [],
  diJunctions = [],
  ambiguousIndelRegions = [],
  ambiguousMaskIntervals = [],
  ambiguousNCount = 0,
  orphanClipWarnings = [],
  tandemDuplications = [],
  sampleId = 'sample',
  selectedRefName = 'contig',
}) {
  const [selectedYScale, setSelectedYScale] = useState('log');
  const [brushWindow, setBrushWindow] = useState(null);
  const chartContainerRef = useRef(null);

  const totalLength = coverageData && coverageData.length > 0 ? coverageData[coverageData.length - 1].pos : 0;

  const dropoutRegions = useMemo(
    () =>
      getInternalDropoutIntervals(
        lowCoverageIntervals,
        callableTargetIntervals,
        coverageData,
        minCoverageThreshold
      ),
    [lowCoverageIntervals, callableTargetIntervals, coverageData, minCoverageThreshold]
  );

  if (!coverageData || coverageData.length === 0) {
    return (
      <div className="flex flex-col items-center justify-center h-56 text-[#6B7280] glass-panel text-[13px]">
        <AlertCircle className="w-6 h-6 mb-2 text-[#A62C22]" />
        <p>No coverage profile available for this sample.</p>
      </div>
    );
  }

  const safeThreshold = Math.max(0, Number(minCoverageThreshold) || 0);
  const logConfig = computeLogScaleConfig(
    coverageData.map((d) => d.depth),
    safeThreshold
  );

  const chartData = coverageData.map((d) => ({
    ...d,
    displayDepth: selectedYScale === 'log' ? Math.log10(Math.max(1, d.depth)) : d.depth,
  }));

  const fullMaxCoord = Math.max(
    1,
    totalLength,
    ...(consensusLargeIndels || []).map((d) => Number(d.del_end ?? d.position) || 0),
    ...(ambiguousMaskIntervals || []).map((iv) => Number(iv.end) || 0),
    ...dropoutRegions.map((r) => Number(r.end) || 0)
  );

  const seriesKey = `${sampleId}::${selectedRefName}::${chartData.length}::${totalLength}`;
  const activeStartIdx =
    brushWindow && brushWindow.key === seriesKey
      ? Math.max(0, Math.min(chartData.length - 1, brushWindow.startIndex))
      : 0;
  const activeEndIdx =
    brushWindow && brushWindow.key === seriesKey
      ? Math.max(activeStartIdx, Math.min(chartData.length - 1, brushWindow.endIndex))
      : chartData.length - 1;

  const isZoomed = activeStartIdx > 0 || activeEndIdx < chartData.length - 1;
  const xDomain = isZoomed
    ? [
        chartData[activeStartIdx]?.pos ?? 1,
        Math.max((chartData[activeStartIdx]?.pos ?? 1) + 1, chartData[activeEndIdx]?.pos ?? fullMaxCoord),
      ]
    : [1, fullMaxCoord];

  const handleBrushChange = (range) => {
    if (!range || typeof range.startIndex !== 'number' || typeof range.endIndex !== 'number') return;
    setBrushWindow({ key: seriesKey, startIndex: range.startIndex, endIndex: range.endIndex });
  };

  const cutoffY = selectedYScale === 'log' ? Math.log10(Math.max(1, safeThreshold)) : safeThreshold;

  const handleExportSvg = () => {
    const svg = chartContainerRef.current?.querySelector('svg.recharts-surface');
    if (!svg) return;
    const svgText = serializeSvgElement(svg);
    triggerBrowserDownload(svgText, `viromics_${sampleId}_${selectedRefName}_coverage.svg`, 'image/svg+xml;charset=utf-8;');
  };

  return (
    <div className="p-5 glass-panel flex flex-col gap-4">
      <div className="flex flex-col sm:flex-row sm:items-center justify-between gap-3">
        <div>
          <h3 className="text-[16px] font-semibold text-[#111827]">Genome Coverage Depth</h3>
          <p className="text-[12px] text-[#6B7280] mt-0.5">
            Drag the brush at the bottom to zoom into specific genes or amplicon zones
          </p>
        </div>

        <div className="flex items-center gap-2 shrink-0">
          <div className="flex bg-[#F1F3F5] border border-[#E2E6EA] rounded-[4px] p-0.5">
            <button
              onClick={() => setSelectedYScale('log')}
              className={`px-2.5 py-1 text-xs font-medium rounded-[3px] transition-colors ${
                selectedYScale === 'log'
                  ? 'bg-[#0F5C6E] text-white font-semibold'
                  : 'text-[#4B5563] hover:text-[#111827]'
              }`}
            >
              Log Scale
            </button>
            <button
              onClick={() => setSelectedYScale('linear')}
              className={`px-2.5 py-1 text-xs font-medium rounded-[3px] transition-colors ${
                selectedYScale === 'linear'
                  ? 'bg-[#0F5C6E] text-white font-semibold'
                  : 'text-[#4B5563] hover:text-[#111827]'
              }`}
            >
              Linear
            </button>
          </div>
          <button
            onClick={handleExportSvg}
            className="flex items-center gap-1.5 px-3 py-1.5 bg-white border border-[#CBD2D9] text-[#111827] text-xs font-semibold rounded-[4px] hover:border-[#0F5C6E] hover:text-[#0F5C6E] transition-colors whitespace-nowrap"
          >
            <Download className="w-3.5 h-3.5 text-[#0F5C6E]" />
            Export SVG
          </button>
        </div>
      </div>

      {consensusLargeIndels && consensusLargeIndels.length > 0 && (() => {
        const hasIns = consensusLargeIndels.some((d) => (d.svtype || 'DEL').toUpperCase() === 'INS');
        const hasDel = consensusLargeIndels.some((d) => (d.svtype || 'DEL').toUpperCase() !== 'INS');
        const titleWord =
          hasIns && hasDel
            ? `Large Indels (${consensusLargeIndels.length})`
            : hasIns
              ? consensusLargeIndels.length === 1
                ? 'Insertion'
                : `Insertions (${consensusLargeIndels.length})`
              : consensusLargeIndels.length === 1
                ? 'Deletion'
                : `Deletions (${consensusLargeIndels.length})`;
        return (
          <div className="bg-[#EAF3F5] border border-[#B9D6DD] rounded-[4px] px-3.5 py-2.5 flex items-start gap-2.5">
            <Scissors className="w-4 h-4 text-[#0F5C6E] shrink-0 mt-0.5" />
            <div className="flex-1 text-xs">
              <span className="font-semibold text-[#0B4654]">
                Consensus {titleWord} Resolved
              </span>
              <div className="flex flex-wrap gap-1.5 mt-1 font-mono text-[11px] tabular-nums">
                {consensusLargeIndels.map((d, idx) => {
                  const isIns = (d.svtype || 'DEL').toUpperCase() === 'INS';
                  return (
                    <span
                      key={`cdel-${idx}`}
                      className="inline-flex items-center gap-1 bg-white text-[#0B4654] border border-[#B9D6DD] px-2 py-0.5 rounded-[4px]"
                    >
                      <span>
                        {isIns
                          ? `Consensus Insertion: ${d.position.toLocaleString()} bp (+${d.length} bp, ${(d.af * 100).toFixed(1)}% AF)`
                          : `Consensus Deletion: ${d.del_start.toLocaleString()}–${d.del_end.toLocaleString()} (${d.length} bp, ${(d.af * 100).toFixed(1)}% AF)`}
                      </span>
                      {d.near_primer && (
                        <span className="text-[10px] text-[#8C5308] bg-[#FDF6E7] border border-[#EBD29B] px-1 rounded-[3px]">
                          NEAR_PRIMER
                        </span>
                      )}
                    </span>
                  );
                })}
              </div>
              <span className="text-[#4B5563] block mt-1 text-[11px]">
                {hasDel && hasIns
                  ? 'Cleanly applied to consensus FASTA via competitive haplotype re-scoring; deleted intervals excluded from internal N-dropout penalties.'
                  : hasIns
                    ? 'Cleanly incorporated into consensus FASTA via competitive local haplotype re-scoring.'
                    : 'Cleanly excised from consensus FASTA and excluded from internal N-dropout penalties.'}
              </span>
            </div>
          </div>
        );
      })()}

      {diJunctions && diJunctions.length > 0 && (
        <div className="bg-[#FDF6E7] border border-[#EBD29B] rounded-[4px] px-3.5 py-2.5 flex items-start gap-2.5">
          <AlertTriangle className="w-4 h-4 text-[#8C5308] shrink-0 mt-0.5" />
          <div className="flex-1 text-xs">
            <span className="font-semibold text-[#8C5308]">
              Defective Interfering (DI_JUNCTION) RNA Detected ({diJunctions.length})
            </span>
            <span className="text-[#4B5563] block mt-0.5 font-mono text-[11px] tabular-nums">
              {diJunctions
                .slice(0, 4)
                .map(
                  (d) =>
                    `${d.del_start.toLocaleString()}–${d.del_end.toLocaleString()} (${d.length.toLocaleString()} bp, ${(d.af * 100).toFixed(1)}% AF)`
                )
                .join('; ')}
              {diJunctions.length > 4 ? ` (+${diJunctions.length - 4} more)` : ''}. Blocked from consensus FASTA by the large-indel length ceiling.
            </span>
          </div>
        </div>
      )}

      {ambiguousIndelRegions && ambiguousIndelRegions.length > 0 && (
        <div className="bg-[#FDF6E7] border border-[#EBD29B] rounded-[4px] px-3.5 py-2.5 flex items-start gap-2.5">
          <AlertTriangle className="w-4 h-4 text-[#8C5308] shrink-0 mt-0.5" />
          <div className="flex-1 text-xs">
            <span className="font-semibold text-[#8C5308]">
              Ambiguous Overlapping Deletions (AMBIGUOUS_OVERLAPPING_DEL)
            </span>
            <span className="text-[#4B5563] block mt-0.5 font-mono text-[11px] tabular-nums">
              {ambiguousIndelRegions
                .map(
                  (r) =>
                    `${r.start.toLocaleString()}–${r.end.toLocaleString()} (${r.competing_deletions?.length || 0} competing alleles, combined ${(r.combined_af * 100).toFixed(1)}% AF)`
                )
                .join('; ')}
              . No single allele reached strict majority; excluded from consensus FASTA and retained individually in VCF.
            </span>
          </div>
        </div>
      )}

      {((tandemDuplications && tandemDuplications.length > 0) || (orphanClipWarnings && orphanClipWarnings.length > 0)) && (
        <div className="bg-[#F8F9FA] border border-[#CBD2D9] rounded-[4px] px-3.5 py-2.5 flex items-start gap-2.5">
          <AlertTriangle className="w-4 h-4 text-[#4B5563] shrink-0 mt-0.5" />
          <div className="flex-1 text-xs">
            <span className="font-semibold text-[#111827]">
              Informational Structural Clip Signatures (Consensus Unchanged)
            </span>
            <div className="text-[#4B5563] mt-0.5 font-mono text-[11px] tabular-nums space-y-0.5">
              {tandemDuplications && tandemDuplications.length > 0 && (
                <div>
                  Tandem duplication signature:{' '}
                  {tandemDuplications
                    .slice(0, 3)
                    .map(
                      (t) =>
                        `${t.start.toLocaleString()}–${t.end.toLocaleString()} (${t.length} bp, ${t.supporting_reads} reads${t.explained_by_translocation ? '; explained by resolved INS+DEL translocation' : ''})`
                    )
                    .join(', ')}
                </div>
              )}
              {orphanClipWarnings && orphanClipWarnings.length > 0 && (
                <div>
                  Orphan soft-clip pileup (potential insertion):{' '}
                  {orphanClipWarnings
                    .slice(0, 3)
                    .map((w) => `${w.position.toLocaleString()} bp (${w.side}, ${(w.clip_fraction * 100).toFixed(0)}% clipped)`)
                    .join(', ')}
                </div>
              )}
            </div>
          </div>
        </div>
      )}

      {(ambiguousNCount > 0 || (ambiguousMaskIntervals && ambiguousMaskIntervals.length > 0)) && (
        <div className="bg-[#FDF6E7] border border-[#EBD29B] rounded-[4px] px-3.5 py-2.5 flex items-start gap-2.5">
          <AlertTriangle className="w-4 h-4 text-[#8C5308] shrink-0 mt-0.5" />
          <div className="flex-1 text-xs">
            <span className="font-semibold text-[#8C5308]">
              Unresolved / Split-Allele Ambiguity Masks ({ambiguousNCount.toLocaleString()} high-depth bp)
            </span>
            <span className="text-[#4B5563] block mt-0.5 font-mono text-[11px] tabular-nums">
              {ambiguousMaskIntervals && ambiguousMaskIntervals.length > 0
                ? `${ambiguousMaskIntervals
                    .slice(0, 5)
                    .map((iv) => (iv.start === iv.end ? `${iv.start.toLocaleString()}` : `${iv.start.toLocaleString()}–${iv.end.toLocaleString()}`))
                    .join(', ')}${ambiguousMaskIntervals.length > 5 ? ` (+${ambiguousMaskIntervals.length - 5} more)` : ''}. `
                : ''}
              High-depth sites where neither REF nor any single ALT reached consensus majority were masked as &apos;N&apos; via ambiguity_mask.bed (distinct from coverage dropouts).
            </span>
          </div>
        </div>
      )}

      {dropoutRegions.length > 0 && (
        <div className="bg-[#FCEEEB] border border-[#EBBDB8] rounded-[4px] px-3.5 py-2.5 flex items-start gap-2.5">
          <AlertCircle className="w-4 h-4 text-[#A62C22] shrink-0 mt-0.5" />
          <div className="flex-1 text-xs">
            <span className="font-semibold text-[#A62C22]">
              Internal Dropouts Detected ({dropoutRegions.length} {dropoutRegions.length === 1 ? 'region' : 'regions'})
            </span>
            <span className="text-[#4B5563] block mt-0.5 font-mono text-[11px] tabular-nums">
              Depth &lt; {minCoverageThreshold}x inside callable target intervals at:{' '}
              {dropoutRegions.slice(0, 4).map((r) => `${r.start.toLocaleString()}–${r.end.toLocaleString()}`).join(', ')}
              {dropoutRegions.length > 4 ? ` (+${dropoutRegions.length - 4} more)` : ''}. Masked as &apos;N&apos; in consensus FASTA.
            </span>
          </div>
        </div>
      )}

      <div ref={chartContainerRef} className="h-72 w-full mt-1 select-none">
        <ResponsiveContainer width="100%" height="100%">
          <AreaChart data={chartData} margin={{ top: 18, right: 16, left: 4, bottom: 0 }}>
            <defs>
              <linearGradient id="coverageGradient" x1="0" y1="0" x2="0" y2="1">
                <stop offset="5%" stopColor="#0F5C6E" stopOpacity={0.22} />
                <stop offset="95%" stopColor="#0F5C6E" stopOpacity={0.02} />
              </linearGradient>
            </defs>
            <CartesianGrid strokeDasharray="3 3" stroke="#E5E7EB" />
            {(consensusLargeIndels || [])
              .filter((d) => (d.svtype || 'DEL').toUpperCase() !== 'INS')
              .slice(0, 15)
              .map((d, idx) => (
                <ReferenceArea
                  key={`cdel-area-${idx}`}
                  x1={d.del_start}
                  x2={d.del_end}
                  fill="#0F5C6E"
                  fillOpacity={0.14}
                  stroke="#0F5C6E"
                  strokeOpacity={0.45}
                  strokeDasharray="3 3"
                  ifOverflow="hidden"
                />
              ))}
            {(consensusLargeIndels || [])
              .filter((d) => (d.svtype || 'DEL').toUpperCase() === 'INS')
              .slice(0, 15)
              .map((d, idx) => (
                <ReferenceLine
                  key={`cins-line-${idx}`}
                  x={d.position}
                  stroke="#0F5C6E"
                  strokeDasharray="3 3"
                  strokeWidth={1.5}
                  ifOverflow="hidden"
                />
              ))}
            {(ambiguousMaskIntervals || []).slice(0, 25).map((iv, idx) => (
              <ReferenceArea
                key={`ambig-${idx}`}
                x1={iv.start}
                x2={Math.max(iv.start + 1, iv.end)}
                fill="#CC8400"
                fillOpacity={0.14}
                ifOverflow="hidden"
              />
            ))}
            {dropoutRegions.slice(0, 25).map((r, idx) => (
              <ReferenceArea
                key={`drop-${idx}`}
                x1={r.start}
                x2={r.end}
                fill="#C0392B"
                fillOpacity={0.1}
                ifOverflow="hidden"
              />
            ))}
            <XAxis
              type="number"
              dataKey="pos"
              domain={xDomain}
              allowDataOverflow
              tickFormatter={(tick) => (fullMaxCoord < 5000 ? `${Math.round(tick)}` : `${(tick / 1000).toFixed(1)}k`)}
              stroke="#CBD2D9"
              tick={{ fill: '#4B5563', fontSize: 11 }}
            />
            <YAxis
              width={48}
              domain={selectedYScale === 'log' ? logConfig.domain : [0, 'auto']}
              ticks={selectedYScale === 'log' ? logConfig.ticks : undefined}
              tickFormatter={(tick) => formatDepthAxisTick(tick, selectedYScale === 'log')}
              stroke="#CBD2D9"
              tick={{ fill: '#4B5563', fontSize: 11 }}
            />
            <Tooltip
              content={
                <CustomTooltip
                  minCoverageThreshold={minCoverageThreshold}
                  consensusLargeIndels={consensusLargeIndels}
                />
              }
            />
            <Area
              type="monotone"
              dataKey="displayDepth"
              stroke="#0F5C6E"
              strokeWidth={1.75}
              fillOpacity={1}
              fill="url(#coverageGradient)"
            />
            <ReferenceLine
              y={cutoffY}
              stroke="#C0392B"
              strokeDasharray="4 4"
              strokeWidth={1.25}
              label={{
                value: `Consensus Cutoff (${minCoverageThreshold}x)`,
                fill: '#A62C22',
                fontSize: 10,
                fontWeight: 600,
                position: 'insideTopRight',
              }}
            />
            <Brush
              dataKey="pos"
              height={28}
              stroke="#CBD2D9"
              fill="#F1F3F5"
              startIndex={activeStartIdx}
              endIndex={activeEndIdx}
              onChange={handleBrushChange}
              tickFormatter={(tick) => (fullMaxCoord < 5000 ? `${tick}` : `${(tick / 1000).toFixed(1)}k`)}
              travellerWidth={8}
            />
          </AreaChart>
        </ResponsiveContainer>
      </div>
    </div>
  );
}
