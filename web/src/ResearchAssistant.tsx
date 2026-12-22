import {useEffect, useRef} from 'react';
import {Alert, Button, Collapse, Input, Tag, Tooltip} from 'antd';
import {ArrowRightOutlined, LoadingOutlined, SendOutlined} from '@ant-design/icons';
import Markdown from 'react-markdown';
import remarkGfm from 'remark-gfm';
import {depthLabels} from './DeepSeekSettings';
import './assistant.css';

type Obj = Record<string, any>;
const toolNames: Record<string, string> = {
  list_operations:'查看可用工具', list_project_files:'浏览项目目录', read_project_file:'读取项目文件',
  list_project_tasks:'查看最近任务', get_task:'读取任务结果', prepare_action:'准备操作卡',
};

export default function ResearchAssistant({settings, groupLabel, project, selectedFile, selectedTask,
  chat, question, thinking, executing, actions, catalog, onQuestion, onSend, onApply, onExecute, onShowTask, onSettings,
  historyLoading, historyError, conversationTitle, conversationStatus, onHistory, onNewConversation}: {
  settings: Obj; groupLabel: string; project: Obj | null; selectedFile: string; selectedTask: Obj | null;
  chat: Obj[]; question: string; thinking: boolean; executing: boolean; actions: Obj[]; catalog: Obj;
  onQuestion: (value: string) => void; onSend: () => void; onApply: (action: Obj) => void;
  onExecute: (action: Obj) => void; onShowTask: (id: string) => void; onSettings: () => void;
  historyLoading: boolean; historyError: string; conversationTitle?: string; conversationStatus?: string;
  onHistory: () => void; onNewConversation: () => void;
}) {
  const scroll = useRef<HTMLDivElement>(null);
  useEffect(() => {if (scroll.current) scroll.current.scrollTop = scroll.current.scrollHeight;}, [chat, actions, thinking]);
  return <aside className="panel assistant-panel">
    <div className="panel-head"><span><span className="ai-star">✧</span> 科研助手</span>
      <Tooltip title={`API 配置：${settings.base_url}；配置密钥不代表本轮已成功调用。`}>
        <Tag color={settings.has_key ? 'cyan' : 'default'} bordered={false}>{settings.model || '未选择模型'}</Tag>
      </Tooltip>
    </div>
    <div className="assistant-context"><span className="context-dot"/> 已关联 {groupLabel}
      <small title={project?.root}>{project?.name || '等待选择项目'}</small>
      <small>{settings.has_key ? 'API 密钥已配置' : '尚未配置 API 密钥'} · <button className="assistant-link" onClick={onSettings}>连接设置</button></small>
      {selectedFile && <small className="assistant-selected" title={selectedFile}>选中文件：{selectedFile}</small>}
    </div>
    <div className="assistant-history-bar"><span title={conversationTitle}>{conversationTitle || '新对话'}</span>
      <Button size="small" onClick={onNewConversation} disabled={thinking || historyLoading}>新对话</Button>
      <Button size="small" onClick={onHistory}>历史对话</Button>
    </div>
    <div className="chat-scroll" ref={scroll}>
      {historyLoading && <div className="thinking"><LoadingOutlined/> 正在恢复对话…</div>}
      {historyError && <Alert type="error" showIcon message={historyError} style={{marginBottom:12}}/>}
      {conversationStatus === 'interrupted' && <Alert type="info" showIcon message="上次回复未完成，问题已保留。可以继续提问。" style={{marginBottom:12}}/>}
      <div className="assistant-guide">模型理解与规划 → 工具读取项目 → 确认操作卡 → SurfaceKit 执行 → 解读真实结果</div>
      {!chat.length && <div className="assistant-intro"><div className="ai-avatar">✧</div>
        <h3>让研究目标变成可执行步骤。</h3>
        <p>我会查看需要的项目资料、提出参数方案，并根据实际计算结果继续分析。</p>
      </div>}
      <div className="assistant-shortcuts">
        <button onClick={() => onQuestion('请先浏览当前项目目录，结合本模块工具，告诉我下一步可以做什么。')}>检查项目并建议下一步 <ArrowRightOutlined/></button>
        <button onClick={() => onQuestion(selectedFile
          ? `请读取项目文件 ${selectedFile}，为它准备一次适合当前模块的分析操作卡，缺少参数时请说明。`
          : '请查看当前模块可用工具和项目文件，帮我准备一次结构分析操作卡。')}>准备分析操作卡 <ArrowRightOutlined/></button>
        <button onClick={() => onQuestion(selectedTask
          ? `请读取任务 ${selectedTask.id} 的实际状态和结果，解释结果或失败原因，并建议下一步。`
          : '请查看本项目最近的工作台任务，读取最近已完成或失败任务的真实结果并解释。')}>解读任务结果 <ArrowRightOutlined/></button>
      </div>
      {chat.map((item, index) => <div key={index} className={'chat-message ' + item.role}>
        <small>{item.role === 'user' ? '你' : item.role === 'error' ? '调用未完成' : 'SurfaceKit 科研助手'}
          {item.created_at && <time> · {new Date(item.created_at*1000).toLocaleString('zh-CN')}</time>}</small>
        {item.role === 'user' ? <div>{item.content}</div> : item.role === 'error'
          ? <Alert type="error" showIcon message={item.content}/>
          : <>
            {item.runtime && <div className="assistant-receipt">
              <b>{item.runtime.provider} 已响应</b> · {item.runtime.response_model || item.runtime.requested_model}
              {item.runtime.thinking_depth && <span>请求的思考深度 · {depthLabels[item.runtime.thinking_depth]}</span>}
              <span>API 请求 {item.runtime.requests} 次{item.runtime.response_model ? '' : ' · 服务未返回模型标识，显示配置名'}</span>
            </div>}
            <div className="assistant-markdown"><Markdown skipHtml disallowedElements={['img']} remarkPlugins={[remarkGfm]}
              components={{a: ({href, children}) => <a href={href} target="_blank" rel="noreferrer">{children}</a>}}>{item.content}</Markdown></div>
            {!!item.events?.length && <Collapse size="small" className="assistant-trace" items={[{
              key:'tools', label:`本轮工具记录 (${item.events.length})`, children:<ol>{item.events.map((event: Obj, i: number) => <li key={i}>
                <b>{toolNames[event.tool] || event.tool}</b> · {event.status === 'error' ? '失败' : event.tool === 'prepare_action' ? '已准备，尚未执行' : '已完成'}
                {event.detail && <code>{event.detail}</code>}
              </li>)}</ol>,
            }]}/>}
          </>}
      </div>)}
      {thinking && <div className="thinking"><LoadingOutlined/> 正在请求模型并处理工具调用…</div>}
      {actions.map((action, index) => {
        const operation = catalog.operations.find((item: Obj) => item.id === action.operation);
        const unavailable = operation?.unavailable_reason || (operation?.show_in_menu === false ? '请使用「生成与编辑吸附模型」。' : '');
        return <div className="action-card" key={index}>
        <Tag color={action.task_id ? 'green' : unavailable ? 'default' : 'cyan'}>{action.task_id ? '已创建后台任务' : unavailable ? '暂不可用' : '待确认操作'}</Tag>
        <b>{operation?.label || action.operation}</b>
        <p>{action.explanation}</p><pre>{JSON.stringify(action.parameters, null, 2)}</pre>
        {action.task_id ? <Button size="small" onClick={() => onShowTask(action.task_id)}>查看任务与结果</Button> : unavailable
          ? <p>{unavailable}</p> : <>
          <Button size="small" onClick={() => onApply(action)} disabled={thinking || executing}>带入参数表</Button>
          <Button size="small" type="primary" onClick={() => onExecute(action)} disabled={thinking || executing}>执行此操作</Button>
        </>}
      </div>;})}
    </div>
    <div className="chat-composer"><Input.TextArea autoSize={{minRows:2, maxRows:5}} value={question}
      onChange={event => onQuestion(event.target.value)} placeholder="描述研究目标，或让我检查当前项目…"
      onKeyDown={event => {if (event.key === 'Enter' && (event.ctrlKey || event.metaKey)) {event.preventDefault(); onSend();}}}/>
      <div><span>Ctrl+Enter 发送 · 操作需确认</span><Button type="primary" shape="circle" aria-label="发送给科研助手"
        icon={<SendOutlined/>} onClick={onSend} loading={thinking} disabled={!project || !question.trim() || historyLoading}/></div>
    </div>
  </aside>;
}
