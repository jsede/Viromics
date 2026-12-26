import React from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { describe, expect, it } from 'vitest';
import { AreaChart, Area, XAxis, YAxis, ReferenceArea, ReferenceLine } from 'recharts';
import CoverageChart from '../../components/CoverageChart.jsx';
import App from '../../App.jsx';

describe('CoverageChart numeric X-axis overlays & App upload fallback (Opus A4 & hygiene)', () => {
  it('renders Recharts ReferenceArea and ReferenceLine overlays for off-bin coordinates on numeric XAxis', () => {
    // Binned coverage profile every 30 bp (1, 31, 61, 91, 121, 151); overlays fall strictly BETWEEN bins!
    const binnedData = [1, 31, 61, 91, 121, 151].map((pos) => ({ pos, displayDepth: 2 }));
    const html = renderToStaticMarkup(
      <AreaChart width={600} height={240} data={binnedData}>
        <ReferenceArea x1={40} x2={85} fill="#0F5C6E" ifOverflow="hidden" />
        <ReferenceLine x={105} stroke="#0F5C6E" ifOverflow="hidden" />
        <XAxis type="number" dataKey="pos" domain={[1, 160]} allowDataOverflow />
        <YAxis domain={[0, 3]} />
        <Area dataKey="displayDepth" isAnimationActive={false} />
      </AreaChart>
    );
    expect(html).toContain('recharts-reference-area-rect');
    expect(html).toContain('recharts-reference-line-line');
    expect(html).not.toContain('NaN');
  });

  it('CoverageChart component configures numeric XAxis and renders banners cleanly without NaN', () => {
    const coverageData = [1, 31, 61, 91, 121, 151].map((pos) => ({ pos, depth: 200 }));
    const html = renderToStaticMarkup(
      <CoverageChart
        coverageData={coverageData}
        minCoverageThreshold={10}
        consensusLargeIndels={[{ svtype: 'DEL', del_start: 40, del_end: 85, length: 46, af: 0.92 }]}
        ambiguousMaskIntervals={[{ start: 100, end: 112 }]}
        ambiguousNCount={13}
        lowCoverageIntervals={[[130, 155]]}
        callableTargetIntervals={[[1, 160]]}
      />
    );
    expect(html).toContain('Consensus Deletion: 40–85');
    expect(html).toContain('Unresolved / Split-Allele Ambiguity Masks');
    expect(html).not.toContain('NaN');
  });

  it('App renders an accessible upload control on initial/fallback screen when no report is loaded yet', () => {
    const html = renderToStaticMarkup(<App />);
    expect(html).toContain('Upload Run Report (.json)');
    expect(html).toContain('type="file"');
    expect(html).toContain('accept=".json,application/json"');
  });
});
