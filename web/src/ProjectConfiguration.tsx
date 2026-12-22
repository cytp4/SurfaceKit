import {useEffect, useRef, useState} from 'react';
import {Alert, App, Button, Collapse, Input, InputNumber, Select, Space, Spin, Switch, Tag} from 'antd';
import {PlusOutlined, ReloadOutlined, SaveOutlined} from '@ant-design/icons';
import {api} from './api';
import './project-configuration.css';

type Value = string | number | boolean | (string | number | null)[] | null;
type Field = {key: string; kind: string; value: Value; choices?: string[]; minimum?: number | null};
type Changes = Record<string, Record<string, Value>>;
type Snapshot = {path: string; revision: string | null; groups: Record<string, Field[]>;
  profiles: Changes; profile_fields: Record<string, Omit<Field, 'value'>>};

const sections: Record<string, string> = {
  project: '项目名称', paths: '赝势目录', directories: '材料库与工作目录', vasp: 'VASP 全局默认值',
  scheduler: 'LSF 作业设置', 'scheduler.queues': '队列与每节点核数',
  'scheduler.queue_host_selectors': '队列节点筛选', surface: '表面结构默认值',
  'surface_slip.calculator': '表面滑移预弛豫设置',
};
const descriptions: Record<string, string> = {
  name: '项目名称', potcar_pbe_root: 'PBE 赝势目录', potcar_lda_root: 'LDA 赝势目录',
  material_library: '材料库', mp_library: 'Materials Project 结构库', inputs_root: '输入目录',
  generated_root: '生成目录', runs_root: '计算目录', analysis_root: '分析目录',
  encut_mode: 'ENCUT 计算方式', encut: '截断能 ENCUT（eV）', encut_round_step: '自动 ENCUT 取整步长（eV）',
  encut_min: '自动 ENCUT 下限（eV）', kpoints_mode: 'K 点模式', kspacing: 'K 点间距（Å⁻¹）',
  bulk_scan_kpoints_mode: '体相扫描 K 点策略', kspacing_bulk: '体相 K 点间距（Å⁻¹）',
  kspacing_surface: '表面 K 点间距（Å⁻¹）', kspacing_adsorption: '吸附 K 点间距（Å⁻¹）',
  kspacing_cluster: '团簇 K 点间距（Å⁻¹）', potcar_family: '赝势类型', potcar_pbe_policy: 'PBE 赝势选择',
  potcar_allow_fallback: '允许赝势回退', potcar_priority_suffixes: '赝势后缀优先级',
  type: '调度系统', default_queue: '默认队列', default_nodes: '默认节点数', auto_queue_select: '自动选择队列',
  dry_run: '作业提交默认仅演练', vasp_module: 'VASP 模块', vacuum_thickness: '真空厚度（Å）',
  bottom_surface_z: '表面底部高度（Å）', default_layers: '默认层数', pre_relax: '预弛豫', registry_grid: '位点采样网格',
  fmax: '力收敛阈值（eV/Å）', max_steps: '最大弛豫步数', kmesh: 'K 点网格', vacuum_axis: '真空轴',
  ediff: '电子收敛阈值 EDIFF', ediffg: '离子收敛阈值 EDIFFG', nsw: '最大离子步数 NSW',
  sigma: '展宽 SIGMA（eV）', ismear: '展宽方式 ISMEAR',
};
const options: Record<string, string> = {
  auto: '自动', auto_enmax: '按 POTCAR ENMAX 自动确定', fixed: '使用固定值', bulk: '体相网格',
  surface: '表面网格', gamma: '仅 Γ 点', manual: '手动网格', fixed_kmesh_for_scan: '整次扫描共用网格',
  per_structure_kspacing: '按每个结构的晶格生成', manual_kmesh: '运行时输入手动网格',
  vasp_recommended_64: 'VASP 推荐赝势',
};
const profileNames: Record<string, string> = {
  bulk_relax_isif2: '体相弛豫', bulk_static: '体相静态计算', surface_relax: '表面弛豫',
  adsorption_relax: '吸附结构弛豫', cluster_relax: '团簇弛豫',
};

function sameValue(a: Value | undefined, b: Value) {
  return JSON.stringify(a) === JSON.stringify(b);
}

function FieldInput({id, field, disabled, onChange}: {
  id: string; field: Field; disabled: boolean; onChange: (value: Value) => void;
}) {
  const {value, kind, minimum, choices} = field;
  if (choices?.length) {
    const values = [...new Set([...choices, ...(typeof value === 'string' ? [value] : [])])];
    return <Select id={id} disabled={disabled} value={value} onChange={onChange}
      options={values.map(option => ({value: option, label: options[option] || option}))}/>;
  }
  if (kind === 'bool') return <Switch id={id} disabled={disabled} checked={value === true} onChange={onChange}/>;
  if (kind === 'int' || kind === 'number') {
    return <InputNumber id={id} disabled={disabled} value={value as number | null} min={minimum ?? undefined}
      step={kind === 'int' ? 1 : 0.01} precision={kind === 'int' ? 0 : undefined} onChange={onChange}/>;
  }
  if (kind === 'mesh') {
    const values = Array.isArray(value) ? value : [null, null, null];
    return <div className="project-config-mesh">{['a', 'b', 'c'].map((axis, index) =>
      <InputNumber key={axis} id={index === 0 ? id : undefined} aria-label={`K 点网格 ${axis}`} prefix={axis}
        disabled={disabled} value={values[index] as number | null} min={1} precision={0}
        onChange={next => onChange(values.map((item, position) => position === index ? next : item))}/>)}</div>;
  }
  if (kind === 'encut') {
    return <MixedTextInput id={id} value={value} disabled={disabled} onChange={text => {
      const trimmed = text.trim();
      const number = Number(trimmed);
      onChange(trimmed && Number.isFinite(number) ? number : trimmed.toLowerCase());
    }} placeholder="auto 或数值，例如 520"/>;
  }
  if (kind === 'integers' || kind === 'strings') {
    return <MixedTextInput id={id} disabled={disabled} value={Array.isArray(value) ? value.join(', ') : value}
      onChange={text => {
        const tokens = text.split(/[,，]/).map(item => item.trim());
        onChange(kind === 'strings' ? (text === '' ? [] : tokens) : tokens.map(item => /^\d+$/.test(item) ? Number(item) : null));
      }} placeholder={kind === 'integers' ? '例如 4, 6, 8' : '用逗号分隔'}/>;
  }
  return <Input id={id} disabled={disabled} value={Array.isArray(value) ? value.join(' ') : String(value ?? '')}
    onChange={event => onChange(event.target.value)}/>;
}

// Keep the exact input text while typing comma-separated values or a decimal.
function MixedTextInput({value, onChange, ...props}: {
  id: string; value: Value; disabled: boolean; onChange: (value: string) => void; placeholder: string;
}) {
  const [draft, setDraft] = useState<string | null>(null);
  return <Input {...props} value={draft ?? String(value ?? '')} onBlur={() => setDraft(null)}
    onChange={event => {setDraft(event.target.value); onChange(event.target.value);}}/>;
}

export default function ProjectConfiguration({project, mode, onSaved}: {
  project: {id: string; name: string; root: string; server_id?: string};
  mode: 'general' | 'profiles'; onSaved: () => void;
}) {
  const {message, modal} = App.useApp();
  const [snapshot, setSnapshot] = useState<Snapshot | null>(null);
  const [changes, setChanges] = useState<Changes>({});
  const [profile, setProfile] = useState('');
  const [tag, setTag] = useState('');
  const [tagType, setTagType] = useState('number');
  const [tagKinds, setTagKinds] = useState<Record<string, string>>({});
  const [loading, setLoading] = useState(true);
  const [saving, setSaving] = useState(false);
  const [error, setError] = useState('');
  const request = useRef(0);
  const endpoint = `/projects/${project.id}/configuration`;

  async function load() {
    const sequence = ++request.current;
    setLoading(true);
    setError('');
    try {
      const data: Snapshot = await api(endpoint);
      if (sequence === request.current) {
        setSnapshot(data);
        setChanges({});
        setTagKinds({});
        setProfile(previous => previous in data.profiles ? previous : Object.keys(data.profiles)[0] || '');
      }
    } catch (failure) {
      if (sequence === request.current) setError((failure as Error).message);
    } finally {
      if (sequence === request.current) setLoading(false);
    }
  }
  useEffect(() => {void load(); return () => {++request.current;};}, [endpoint]);

  const profileSection = `vasp.profiles.${profile}`;
  const profileMode = mode === 'profiles';
  const pending = Object.fromEntries(Object.entries(changes).filter(([section]) =>
    section.startsWith('vasp.profiles.') === profileMode));
  const changedCount = Object.values(pending).reduce((sum, values) => sum + Object.keys(values).length, 0);
  const anyChanges = Object.keys(changes).length > 0;
  const blocked = loading || saving;

  function setValue(section: string, key: string, value: Value | undefined) {
    const original = section.startsWith('vasp.profiles.')
      ? snapshot?.profiles[section.slice('vasp.profiles.'.length)]?.[key]
      : snapshot?.groups[section]?.find(item => item.key === key)?.value;
    setChanges(previous => {
      const values = {...previous[section]};
      if (value === undefined || sameValue(original, value)) delete values[key];
      else values[key] = value;
      const next = {...previous};
      if (Object.keys(values).length) next[section] = values;
      else delete next[section];
      return next;
    });
  }

  async function save() {
    if (!snapshot || !changedCount || blocked) return;
    if (Object.values(pending).some(values => Object.values(values).some(value => value === null ||
      (Array.isArray(value) && value.some(item => item === null))))) {
      setError('请填写完整的数值和列表后保存。');
      return;
    }
    setSaving(true);
    setError('');
    try {
      const saved = await api(endpoint, {revision: snapshot.revision, updates: pending});
      setSnapshot(saved);
      setChanges(previous => Object.fromEntries(Object.entries(previous).filter(([section]) => !(section in pending))));
      message.success(profileMode ? '已保存为项目的 VASP 默认参数' : '已保存项目计算配置');
      onSaved();
    } catch (failure) {
      setError((failure as Error).message);
    } finally {
      setSaving(false);
    }
  }

  function reload() {
    if (anyChanges) modal.confirm({title: '重新加载项目配置？', content: '尚未保存的修改将被丢弃。',
      okText: '重新加载', cancelText: '继续编辑', onOk: () => load()});
    else void load();
  }

  function row(section: string, field: Field, label?: string, removable = false) {
    const id = `config-${section.replaceAll('.', '-')}-${field.key}`;
    const modified = Object.hasOwn(changes[section] || {}, field.key);
    const actual = {...field, value: modified ? changes[section][field.key] : field.value};
    return <div className="project-config-field" key={field.key}>
      <label htmlFor={id}>{label || descriptions[field.key] || field.key}
        {modified && <span className="project-config-dot" aria-label="已修改"/>}</label>
      <FieldInput id={id} field={actual} disabled={blocked} onChange={value => setValue(section, field.key, value)}/>
      {field.key === 'potcar_priority_suffixes' && <small>用逗号分隔。首项留空代表优先尝试无后缀的赝势。</small>}
      {removable && <Button type="link" size="small" disabled={blocked} onClick={() => setValue(section, field.key, undefined)}>撤销新增</Button>}
    </div>;
  }

  const profileValues = {...snapshot?.profiles[profile], ...changes[profileSection]};
  const modeKey = Object.keys(profileValues).find(key => key.toLowerCase() === 'kpoints_mode') || 'kpoints_mode';
  const gridMode = String(profileValues[modeKey] ?? 'auto').toLowerCase();
  const metadata = snapshot?.profile_fields || {};
  const profileRows = Object.entries(profileValues).map(([key, value]): Field => {
    const schema = metadata[key.toLowerCase()];
    const original = snapshot?.profiles[profile]?.[key];
    const example = original ?? value;
    return {...schema, key, value, kind: schema?.kind ?? tagKinds[`${profileSection}.${key}`] ?? (typeof example === 'boolean' ? 'bool'
      : typeof example === 'number' ? (Number.isInteger(example) ? 'int' : 'number') : 'text')};
  });
  if (gridMode === 'manual' && !profileRows.some(field => field.key.toLowerCase() === 'kmesh')) profileRows.unshift({key: 'kmesh', kind: 'mesh', value: null});
  if (gridMode === 'surface' && !profileRows.some(field => field.key.toLowerCase() === 'vacuum_axis')) {
    profileRows.push({...metadata.vacuum_axis, key: 'vacuum_axis', kind: 'text', value: 'auto'});
  }
  for (const key of ['encut', 'kpoints_mode', 'kspacing']) {
    if (!profileRows.some(field => field.key.toLowerCase() === key)) {
      profileRows.push({...metadata[key], key, kind: metadata[key]?.kind || 'text', value: null});
    }
  }
  const gridKeys = ['kpoints_mode', 'kspacing', 'kmesh', 'vacuum_axis'];

  function addTag() {
    const key = tag.trim().toUpperCase();
    if (!/^[A-Z][A-Z0-9_]{0,79}$/.test(key) || Object.keys(profileValues).some(existing => existing.toUpperCase() === key)
        || ['encut', ...gridKeys].includes(key.toLowerCase())) {
      message.error('请输入尚未存在的 INCAR 标签，例如 NELM 或 ISPIN。');
      return;
    }
    setTagKinds(previous => ({...previous, [`${profileSection}.${key}`]: tagType}));
    setValue(profileSection, key, tagType === 'number' ? null : tagType === 'bool' ? true : '');
    setTag('');
  }

  return <div className="project-configuration">
    <div className="project-config-header">
      <div><h2>{profileMode ? 'VASP 参数模板' : '计算配置'}</h2>
        <p>{project.name} · {project.server_id ? '服务器项目' : '本机项目'}</p></div>
      <Space wrap><Button icon={<ReloadOutlined/>} disabled={blocked} onClick={reload}>重新加载</Button>
        <Button type="primary" icon={<SaveOutlined/>} loading={saving} disabled={!changedCount || loading} onClick={() => void save()}>
          {profileMode ? '保存为项目默认' : '保存配置'}</Button></Space>
    </div>
    <div className="project-config-body">
      <div className="project-config-path"><code>{snapshot?.path || 'workflow.toml'}</code>
        {snapshot?.revision === null && <Tag>尚未保存，显示内置默认值</Tag>}
        {changedCount > 0 && <Tag color="gold">{changedCount} 项待保存</Tag>}
      </div>
      <p className="project-config-note">{profileMode
        ? '后续选择相同模板的新建计算会使用这里的默认值。运行时明确填写的参数优先。'
        : '保存后，新启动的工作流会读取此项目配置。'}</p>
      {error && <Alert type="error" showIcon message={error}/>}
      {loading && <div className="project-config-loading"><Spin/> 正在读取项目配置</div>}
      {snapshot && (profileMode ? <>
        <div className="project-config-profile"><label htmlFor="project-vasp-profile">计算模板</label>
          <Select id="project-vasp-profile" value={profile} disabled={blocked} onChange={value => {setProfile(value); setTag('');}}
            options={Object.keys(snapshot.profiles).map(key => ({value: key, label: profileNames[key] ? `${profileNames[key]} · ${key}` : key}))}/>
        </div>
        <h3>KPOINTS</h3>
        {gridMode === 'manual' && /surface|adsorption/.test(profile) &&
          <p className="project-config-note">真空方向的 K 点数应设为 1。</p>}
        <div className="project-config-grid">{profileRows.filter(field => gridKeys.includes(field.key.toLowerCase())).map(field =>
          row(profileSection, field, descriptions[field.key.toLowerCase()]))}</div>
        <h3>INCAR</h3>
        <div className="project-config-grid">{profileRows.filter(field => !gridKeys.includes(field.key.toLowerCase())).map(field =>
          row(profileSection, field, descriptions[field.key.toLowerCase()] || field.key.toUpperCase(),
            Boolean(tagKinds[`${profileSection}.${field.key}`] && !Object.hasOwn(snapshot.profiles[profile] || {}, field.key))))}</div>
        <div className="project-config-add"><Input aria-label="新增 INCAR 标签" placeholder="INCAR 标签，例如 NELM" value={tag}
          onChange={event => setTag(event.target.value)} onPressEnter={addTag} disabled={blocked}/>
          <Select aria-label="标签类型" value={tagType} onChange={setTagType} disabled={blocked}
            options={[{value: 'number', label: '数字'}, {value: 'text', label: '文本'}, {value: 'bool', label: '开关'}]}/>
          <Button icon={<PlusOutlined/>} disabled={blocked || !tag.trim()} onClick={addTag}>添加标签</Button></div>
      </> : <Collapse defaultActiveKey={['vasp', 'scheduler']} items={Object.entries(sections).map(([section, label]) => ({
        key: section, label,
        children: <div className="project-config-grid">{snapshot.groups[section]?.length
          ? snapshot.groups[section].map(field => row(section, field)) : <span className="project-config-note">当前项目未配置此项</span>}</div>,
      }))}/>)}
    </div>
  </div>;
}
