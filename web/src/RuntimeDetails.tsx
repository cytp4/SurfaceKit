import {Alert, Descriptions, Typography} from 'antd';

export default function RuntimeDetails({runtime}: {runtime: Record<string, any>}) {
  const path = (value?: string) => value
    ? <Typography.Text copyable code style={{overflowWrap: 'anywhere'}}>{value}</Typography.Text>
    : '此远程版本未提供';
  return <>
    <Alert type="success" showIcon message={`${runtime.server_name} 的 SurfaceKit 工作台已就绪`}/>
    {runtime.discovered && <p>已自动找到并验证此账号的 SurfaceKit 环境。下次启动将使用下方保存的启动脚本。</p>}
    <Descriptions column={1} bordered size="small" style={{marginTop: 16}} items={[
      {key: 'version', label: 'SurfaceKit 实际版本', children: `v${runtime.version}`},
      {key: 'server', label: '计算服务器', children: `${runtime.host}:${runtime.port}`},
      {key: 'source', label: 'SurfaceKit 源码目录', children: path(runtime.package_path)},
      {key: 'python', label: 'Python 实际版本', children: runtime.python},
      {key: 'executable', label: 'Python 程序路径', children: path(runtime.python_executable)},
      {key: 'command', label: 'SurfaceKit 启动脚本', children: path(runtime.python_command)},
      {key: 'project', label: '当前工作目录', children: path(runtime.project_root)},
    ]}/>
    <p>网页通过 SSH 使用以上运行环境执行所选操作，无需在终端手动 source。路径可点击复制。</p>
  </>;
}
