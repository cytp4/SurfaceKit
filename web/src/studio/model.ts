import samples from '../../../surface_workflow/data/studio_samples.json';

export type Sample = keyof typeof samples;

export type Draft = { id: string; name: string; sample: Sample; created: number; parent?: string };
export const materials = {
  slab: {
    name: 'Cu (111) 表面',
    formula: 'Cu₆₄',
    type: '表面',
    source: '由 mp-30 构建 · 未弛豫',
    repeat: [1, 1, 1],
    data: samples.slab,
  },
  cup2: {
    name: 'CuP₂ 晶体',
    formula: 'CuP₂',
    type: '体相',
    source: 'Materials Project · mp-927',
    repeat: [2, 2, 1],
    data: samples.cup2,
  },
  cu: {
    name: 'Cu 原胞',
    formula: 'Cu',
    type: '体相',
    source: 'Materials Project · mp-30',
    repeat: [3, 3, 3],
    data: samples.cu,
  },
};
export const ids = Object.keys(materials) as Sample[];
export const groups = [
  { name: '体系设置', classic: '01', tools: ['结构信息', '显示设置', '计算参数', '赝势配置'] },
  {
    name: '体相研究',
    classic: '03',
    tools: ['晶格参数', '空间群分析', '晶格扫描', 'EOS 拟合', '体相参考库'],
  },
  {
    name: '表面研究',
    classic: '04',
    tools: ['表面信息', '晶面切割', '超胞显示', '真空层', '固定原子', '表面弛豫'],
  },
  {
    name: '吸附研究',
    classic: '05',
    tools: ['吸附位点', '单原子吸附', '覆盖度', '双原子吸附', '替位与填隙'],
  },
  { name: '对称性', classic: '06', tools: ['平面群分析', '不对称单元', '同胞子群', '对称吸附', '自由网格'] },
  { name: '团簇研究', classic: '07', tools: ['自由团簇建模', '团簇放到表面', '团簇弛豫', '计算记录'] },
];
const prefix = 'surfacekit.preview.draft.';
export function drafts(): Draft[] {
  return Object.keys(localStorage)
    .filter((k) => k.startsWith(prefix))
    .flatMap((k) => {
      try {
        const value = JSON.parse(localStorage.getItem(k) || 'null');
        return value &&
          prefix + value.id === k &&
          ids.includes(value.sample) &&
          typeof value.name === 'string'
          ? [value]
          : [];
      } catch {
        return [];
      }
    })
    .sort((a, b) => b.created - a.created);
}
export function createDraft(name: string, sample: Sample, parent?: string) {
  const draft = { id: crypto.randomUUID(), name: name.trim(), sample, created: Date.now(), parent };
  localStorage.setItem(prefix + draft.id, JSON.stringify(draft));
  return draft;
}
export function discard(draft: Draft) {
  localStorage.removeItem(prefix + draft.id);
  localStorage.removeItem('surfacekit.preview.view.' + draft.id);
}
export function poscar(sample: Sample) {
  const data = materials[sample].data;
  const species = Array.from(new Set(data.elements));
  const rows = (points: number[][]) => points.map((p) => p.join('  '));
  return [
    materials[sample].name,
    '1.0',
    ...rows(data.cell),
    species.join(' '),
    species.map((s) => data.elements.filter((e) => e === s).length).join(' '),
    'Cartesian',
    ...rows(data.positions),
    '',
  ].join('\n');
}
