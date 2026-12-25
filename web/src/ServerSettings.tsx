import {useState} from 'react';
import {Alert, App, Button, Checkbox, Collapse, Form, Input, InputNumber, Modal, Select, Space} from 'antd';
import {api, ApiError} from './api';

type AuthMode = 'auto' | 'password' | 'key';
export type Server = {
  id: string; name: string; host: string; port: number; username: string;
  python?: string; key_path?: string; auth_mode?: AuthMode; jump_id?: string;
  remember_credentials?: boolean; host_key?: string;
  default_project_root?: string;
};
type Fields = Partial<Server> & {password?: string; passphrase?: string; persist?: boolean};
type HostKey = {host_key: string; fingerprint: string; algorithm?: string};
type RuntimeCandidate = {python: string; runtime_id: string};
const initial = {port: 22, python: 'python3', auth_mode: 'password', persist: false} as const;
const errorText = (error: unknown) => error instanceof Error ? error.message : String(error);

// Keep all legacy IDs available to their projects. Only group the settings list.
function connectionKey(server: Fields, pin = server.host_key) {
  return JSON.stringify([server.host?.toLowerCase(), server.port ?? 22, server.username,
    server.jump_id || null, pin?.trim()]);
}

function PrivateKeyInput({value, onChange, id, browse, picking}: {
  value?: string; onChange?: React.ChangeEventHandler<HTMLInputElement>; id?: string;
  browse?: () => void; picking: boolean;
}) {
  return <Space.Compact block>
    <Input id={id} value={value ?? ''} onChange={onChange} placeholder="C:\\Users\\你\\.ssh\\id_ed25519"/>
    {browse && <Button htmlType="button" onClick={browse} loading={picking}>浏览文件</Button>}
  </Space.Compact>;
}

export default function ServerSettings({open, onClose, servers, onChange, nativeKeyPicker, project, onStarted}: {
  open: boolean; onClose: () => void; servers: Server[]; onChange: (servers: Server[]) => void;
  nativeKeyPicker: boolean;
  project?: {id: string; server_id?: string} | null;
  onStarted: (result: {project: any; runtime: any}) => void;
}) {
  const {message, modal} = App.useApp();
  const [form] = Form.useForm<Fields>();
  const mode = Form.useWatch('auth_mode', form) ?? initial.auth_mode;
  const [editing, setEditing] = useState<Server | null>(null);
  const [runtimeServer, setRuntimeServer] = useState<Server | null>(null);
  const [pythonPath, setPythonPath] = useState('');
  const [runtimes, setRuntimes] = useState<RuntimeCandidate[]>([]);
  const [key, setKey] = useState<HostKey | null>(null);
  const [busy, setBusy] = useState('');
  const [feedback, setFeedback] = useState<{type: 'info' | 'success' | 'error'; text: string; inForm?: boolean} | null>(null);

  const [selected, setSelected] = useState<Record<string, string>>({});
  const groups = new Map<string, Server[]>();
  for (const server of servers) {
    const id = connectionKey(server);
    const group = groups.get(id);
    if (group) group.push(server);
    else groups.set(id, [server]);
  }
  function activeProfile(id: string, group: Server[]) {
    return group.find(item => item.id === selected[id])
      ?? group.find(item => item.id === project?.server_id) ?? group[0];
  }

  function reset(server: Server | null = null) {
    form.resetFields();
    setEditing(server);
    setRuntimeServer(null);
    if (server) form.setFieldsValue({
      auth_mode: server.auth_mode || (server.key_path ? 'key' : 'auto'),
      key_path: server.key_path, persist: !!server.remember_credentials,
    });
    setKey(null);
    setFeedback(null);
  }

  async function run(label: string, action: () => Promise<void>) {
    setFeedback(null);
    setBusy(label);
    try {
      await action();
    } catch (error) {
      if (error instanceof ApiError && error.code === 'missing_runtime') {
        const failed = servers.find(server => label === 'start:' + server.id || label === server.id);
        if (failed) editRuntime(failed);
      }
      if (!(error && typeof error === 'object' && 'errorFields' in error)) {
        setFeedback({type: 'error', text: errorText(error), inForm: ['scan', 'save', 'browse'].includes(label)});
      }
    } finally {
      setBusy('');
    }
  }

  async function scan() {
    setKey(null);
    await run('scan', async () => {
      await form.validateFields();
      const fields = form.getFieldsValue(true);
      const {host, port, jump_id} = fields;
      const scanned: HostKey = await api('/servers/scan-key', {host, port, jump_id});
      const id = connectionKey(fields, scanned.host_key);
      const group = groups.get(id);
      if (group) {
        const saved = activeProfile(id, group);
        setEditing(saved);
        if (fields.auth_mode !== 'auto' && !form.isFieldTouched('persist')) {
          form.setFieldValue('persist', !!saved.remember_credentials);
        }
        setFeedback({type: 'info', inForm: true,
          text: `此账号已保存为「${saved.name}」。确认后只更新登录设置，保留原名称、运行环境和项目。`});
        return;
      }
      setKey(scanned);
    });
  }

  function browseKey() {
    void run('browse', async () => {
      const {path} = await api('/servers/pick-private-key', {});
      if (path) form.setFieldValue('key_path', path);
    });
  }

  async function save() {
    await run('save', async () => {
      await form.validateFields();
      const values = form.getFieldsValue(true);
      const credentials = {
        auth_mode: values.auth_mode,
        key_path: values.auth_mode === 'key' ? values.key_path : '',
        password: values.auth_mode === 'password' ? values.password : undefined,
        passphrase: values.auth_mode === 'key' ? values.passphrase : undefined,
        persist: !!values.persist,
      };
      if (editing) {
        const {server} = await api(`/servers/${editing.id}/credential`, credentials);
        onChange(servers.map(item => item.id === server.id ? server : item));
        reset();
        message.success('登录方式已更新');
      } else if (key) {
        const {name, username, host, port, python, jump_id} = values;
        const {already_saved, ...server}: Server & {already_saved?: boolean} = await api('/servers',
          {name, username, host, port, python, jump_id, host_key: key.host_key, ...credentials});
        onChange([server, ...servers.filter(item => item.id !== server.id)]);
        reset();
        setFeedback(already_saved
          ? {type: 'info', text: `此账号已保存为「${server.name}」。如需修改凭据，请点击「登录设置」。`}
          : {type: 'success', text: `已保存 ${server.name}，可在列表中测试连接。`});
      }
    });
  }

  function test(server: Server) {
    void run(server.id, async () => {
      try {
        await api(`/servers/${server.id}/test`, {ssh_only: true});
      } catch (error) {
        throw new Error(`${server.name}：${errorText(error)}`);
      }
      const result = await api(`/servers/${server.id}/test`, {root: '~'});
      setFeedback({type: 'success', text: `${server.name} 的 SSH 登录与远程 SurfaceKit 均已验证（v${result.version}，Python ${result.python}）。` +
        (result.discovered ? '已自动找到可用环境，点击「启动 SurfaceKit」后将保存。' : '')});
    });
  }

  function start(server: Server) {
    void run('start:' + server.id, async () => {
      const result = await api(`/servers/${server.id}/start`, {
        project_id: project?.server_id === server.id ? project.id : null,
      });
      if (result.runtime.discovered) {
        onChange(servers.map(item => item.id === server.id ? {...item, python: result.runtime.python_command} : item));
      }
      reset();
      onStarted(result);
      message.success(`${server.name} 的 SurfaceKit 工作台已就绪`);
    });
  }

  function editRuntime(server: Server) {
    reset();
    setRuntimeServer(server);
    setPythonPath(server.python ?? 'python3');
    setRuntimes([]);
  }

  function findRuntimes(server: Server) {
    void run('runtime-find', async () => {
      const result: RuntimeCandidate[] = await api(`/servers/${server.id}/runtimes`);
      setRuntimes(result);
      if (!result.length) setFeedback({type: 'info', text: '此 SSH 帐户下未找到已安装的 SurfaceKit 启动脚本。可以填写其他已安装的路径。'});
    });
  }

  function saveRuntime(server: Server) {
    void run('runtime-save', async () => {
      const {server: updated, runtime} = await api(`/servers/${server.id}/runtime`, {
        python: pythonPath.trim(), expected_python: server.python ?? 'python3',
      });
      onChange(servers.map(item => item.id === updated.id ? updated : item));
      reset();
      setFeedback({type: 'success', text: `${updated.name} 的运行环境已验证并保存（SurfaceKit v${runtime.version}）。现在可以点击「启动 SurfaceKit」。`});
    });
  }

  function installRuntime(server: Server) {
    const selected = pythonPath.trim();
    const python = selected.includes('/.local/share/surfacekit-web/runtime/') ? 'python3' : selected;
    modal.confirm({
      title: '在计算服务器安装或修复 SurfaceKit？',
      content: <>
        <p>将通过 SSH 使用 {server.username}@{server.host} 上的 {python}，在该账号的主目录内新建独立的 SurfaceKit 环境。</p>
        <p>将上传 SurfaceKit 远程工作模块、科学计算源码和配套数据。不会上传项目文件和密钥。验证通过后保存启动路径，保留原环境。</p>
      </>,
      okText: '确认安装', cancelText: '取消',
      onOk: () => run('runtime-install', async () => {
        const {server: updated} = await api(`/servers/${server.id}/runtime/install`, {
          python, expected_python: server.python ?? 'python3', confirm: true,
        });
        onChange(servers.map(item => item.id === updated.id ? updated : item));
        reset();
        setFeedback({type: 'success', text: `${server.name} 已安装并验证远程环境。请点击「启动 SurfaceKit」。`});
      }),
    });
  }

  return <Modal open={open} width={660} title="SSH 计算服务器" footer={null} destroyOnHidden
    onCancel={() => {if (!busy) {reset(); onClose();}}}>
    <div className="saved-servers">
      {Array.from(groups, ([id, group]) => {
        const server = activeProfile(id, group);
        return <div key={server.id}>
          <Space wrap>
            {group.length === 1 ? <b>{server.name}</b> :
              <Select size="small" aria-label="切换已保存的连接" value={server.id} disabled={!!busy}
                style={{minWidth: 125}} onChange={value => {reset(); setSelected({...selected, [id]: value});}}
                options={group.map(item => ({value: item.id, label: item.name}))}/>}
            <span>{server.username}@{server.host}:{server.port || 22}</span>
            {server.jump_id && <span>经 {servers.find(s => s.id === server.jump_id)?.name || '跳板机'}</span>}
          </Space>
          <Space wrap>
            <Button type="primary" size="small" loading={busy === 'start:' + server.id}
              disabled={!!busy} onClick={() => start(server)}>启动 SurfaceKit</Button>
            <Button size="small" loading={busy === server.id} disabled={!!busy} onClick={() => test(server)}>测试连接</Button>
            <Button size="small" disabled={!!busy} onClick={() => editRuntime(server)}>运行环境</Button>
            <Button size="small" disabled={!!busy} onClick={() => reset(server)}>登录设置</Button>
          </Space>
        </div>;
      })}
    </div>
    {feedback && !feedback.inForm && <Alert showIcon type={feedback.type} message={feedback.text} style={{marginBottom: 16}}/>}
    {runtimeServer ? <section aria-label="远程运行环境">
      <h3>{runtimeServer.name} 的远程运行环境</h3>
      <Form layout="vertical" disabled={!!busy} onFinish={() => saveRuntime(runtimeServer)}>
        <Form.Item label="服务器 Python 或 SurfaceKit 启动脚本" htmlFor="runtime-python"
          extra="保存前会通过 SSH 验证新路径。登录信息与项目设置独立保存。">
          <Input id="runtime-python" value={pythonPath} onChange={event => setPythonPath(event.target.value)}/>
        </Form.Item>
        {runtimes.length > 0 && <Form.Item label="已找到的启动脚本" htmlFor="runtime-candidates">
          <Select id="runtime-candidates" placeholder="选择一个已安装的环境"
            value={runtimes.some(candidate => candidate.python === pythonPath) ? pythonPath : undefined}
            options={runtimes.map(candidate => ({value: candidate.python, label: candidate.python}))}
            onChange={setPythonPath}/>
        </Form.Item>}
        <Space wrap>
          <Button onClick={() => findRuntimes(runtimeServer)} loading={busy === 'runtime-find'}>查找已安装环境</Button>
          <Button type="primary" htmlType="submit" disabled={!pythonPath.trim() || !!busy}
            loading={busy === 'runtime-save'}>验证并保存运行环境</Button>
          <Button onClick={() => reset()}>返回</Button>
        </Space>
        <Alert style={{marginTop: 16}} type="info" showIcon message="没有可用环境或启动脚本已失效？"
          description="使用上方的科学计算 Python 安装远程工作模块。原路径是托管脚本时，默认使用 python3。"
          action={<Button disabled={!pythonPath.trim() || !!busy} loading={busy === 'runtime-install'}
            onClick={() => installRuntime(runtimeServer)}>安装或修复</Button>}/>
      </Form>
    </section> : <>
    <h3>{editing ? `编辑 ${editing.name} 的登录设置` : '添加计算服务器'}</h3>
    <Form form={form} layout="vertical" initialValues={initial} disabled={!!busy}
      onValuesChange={changed => {
        if ('host' in changed || 'port' in changed || 'username' in changed || 'jump_id' in changed) {
          setKey(null); setFeedback(null);
        }
      }}>
      {!editing && <>
        <div className="form-two">
          <Form.Item name="name" label="名称" rules={[{required: true, whitespace: true}]}><Input/></Form.Item>
          <Form.Item name="username" label="用户名" rules={[{required: true, whitespace: true}]}><Input autoComplete="off"/></Form.Item>
          <Form.Item name="host" label="服务器地址" rules={[{required: true, whitespace: true}]}><Input placeholder="主机名或 IP"/></Form.Item>
          <Form.Item name="port" label="SSH 端口" extra="填写平时 SSH 软件使用的端口，默认 22。"
            rules={[{required: true, type: 'integer', min: 1, max: 65535}]}><InputNumber min={1} max={65535}/></Form.Item>
        </div>
        <Form.Item name="python" label="服务器 Python 路径" extra="可保留 python3。启动时如缺少 SurfaceKit，工作台会自动查找该账号已安装的环境。"
          rules={[{required: true, whitespace: true}]}><Input/></Form.Item>
        <Collapse style={{marginBottom: 16}} items={[{
          key: 'route', label: '高级网络设置（默认直连）',
          children: <>
            <p>跳板机是连接内网计算服务器的中转 SSH 主机。能直接访问计算服务器时，保持直连即可。</p>
            <Form.Item name="jump_id" label="通过跳板机连接"
              extra="只有管理员要求经跳板访问时才设置。先在本界面把跳板机作为普通服务器添加并测试，再从这里选中它。">
              <Select allowClear placeholder="直连，不使用跳板机"
                options={servers.filter(server => !server.jump_id).map(server => ({value: server.id, label: server.name}))}/>
            </Form.Item>
          </>,
        }]}/>
      </>}
      <Form.Item name="auth_mode" label="SSH 登录方式"><Select options={[
        {value: 'password', label: '账号密码'},
        {value: 'key', label: '私钥文件'},
        {value: 'auto', label: 'SSH Agent 或本机默认密钥'},
      ]}/></Form.Item>
      {mode === 'password' && <Form.Item name="password" label="SSH 服务器密码" preserve={false}
        extra={editing ? '留空时沿用已有密码。' : undefined} rules={[{required: !editing}]}>
        <Input.Password autoComplete="new-password"/>
      </Form.Item>}
      {mode === 'key' && <>
        <Form.Item name="key_path" label="本机 SSH 私钥文件路径" preserve={false}
          rules={[{required: true, whitespace: true}]}
          extra={nativeKeyPicker ? '可浏览文件夹选择私钥，也可直接输入完整路径。' : '请输入运行 SurfaceKit 的电脑上的完整私钥路径。'}>
          <PrivateKeyInput browse={nativeKeyPicker ? browseKey : undefined} picking={busy === 'browse'}/>
        </Form.Item>
        <Form.Item name="passphrase" label="私钥口令（加密私钥填写）" preserve={false}>
          <Input.Password autoComplete="new-password"/>
        </Form.Item>
      </>}
      {mode !== 'auto' && <Form.Item name="persist" valuePropName="checked" preserve={false}>
        <Checkbox>记住{mode === 'key' ? '私钥口令' : '密码'}（保存到本机系统凭据库）</Checkbox>
      </Form.Item>}
      {!editing && <Alert type={key ? 'warning' : 'info'} showIcon
        message={key ? '请核对服务器身份' : busy === 'scan' ? '正在连接 SSH 服务器' : '首次添加需要核对服务器身份'}
        description={key ? <>
          <div>{form.getFieldValue('host')} · SSH 端口 {form.getFieldValue('port')}{key.algorithm ? ` · ${key.algorithm}` : ''}</div>
          <div><code style={{overflowWrap: 'anywhere'}}>{key.fingerprint}</code></div>
          <div>请与管理员提供的 SHA256 值或已有可信 SSH 记录核对。一致后，点击“确认身份并保存”。</div>
        </> : busy === 'scan'
          ? `目标 ${form.getFieldValue('host')}，SSH 端口 ${form.getFieldValue('port')}。正在建立连接并读取服务器身份。`
          : '身份校验码（SSH 指纹）从服务器读取。本机私钥用于你的账号登录。保存身份后，后续连接会自动核对。'}/>}
      {feedback?.inForm && <Alert style={{marginTop: 12}} showIcon type={feedback.type} message={feedback.text}/>}
      <Space style={{marginTop: 16}}>
        <Button type="primary" loading={busy === 'save' || busy === 'scan'}
          onClick={() => void (editing || key ? save() : scan())}>
          {editing ? '保存登录设置' : key ? '确认身份并保存' : '读取服务器身份'}
        </Button>
        {!editing && key && <Button onClick={() => {setKey(null); setFeedback(null);}}>取消核对</Button>}
        {editing && <Button onClick={() => reset()}>返回添加服务器</Button>}
      </Space>
    </Form>
    </>}
  </Modal>;
}
