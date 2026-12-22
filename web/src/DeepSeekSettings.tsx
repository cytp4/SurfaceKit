import {useState} from 'react';
import {Alert, App, AutoComplete, Button, Checkbox, Form, Input, Modal, Select, Space} from 'antd';
import {api} from './api';

export const depthLabels: Record<string, string> = {off:'关闭思考', low:'低', high:'高', max:'最高'};
type Settings = {base_url?: string; model?: string; has_key?: boolean; persist?: boolean; thinking_depth?: string};
export default function DeepSeekSettings({open, settings, onClose, onSaved}: {
  open: boolean; settings: Settings; onClose: () => void; onSaved: (settings: Settings) => void;
}) {
  const {message} = App.useApp();
  const [form] = Form.useForm();
  const [busy, setBusy] = useState('');
  const [feedback, setFeedback] = useState<{ok: boolean; text: string} | null>(null);
  async function submit(test: boolean) {
    try {
      const values = await form.validateFields();
      setBusy(test ? 'test' : 'save'); setFeedback(null);
      const result = await api(test ? '/agent/test' : '/agent/settings', values);
      if (test) {
        setFeedback({ok: true, text: `密钥认证成功，模型 ${result.model} 可用。此测试仅查询模型列表，不发送聊天内容；保存后生效。`});
      } else {
        onSaved(result); onClose(); form.setFieldValue('api_key', '');
        message.success('DeepSeek 设置已保存');
      }
    } catch (error: any) {
      if (!error?.errorFields) setFeedback({ok: false, text: error.message || String(error)});
    } finally {setBusy('');}
  }
  return <Modal open={open} title="DeepSeek 连接设置" destroyOnHidden
    afterClose={() => setFeedback(null)}
    onCancel={() => {if (!busy) {form.setFieldValue('api_key', ''); onClose();}}}
    footer={<Space><Button onClick={() => onClose()} disabled={!!busy}>取消</Button>
      <Button onClick={() => submit(true)} loading={busy === 'test'} disabled={!!busy}>测试连接</Button>
      <Button type="primary" onClick={() => submit(false)} loading={busy === 'save'} disabled={!!busy}>保存设置</Button></Space>}>
    <Form form={form} layout="vertical" clearOnDestroy disabled={!!busy} onValuesChange={() => setFeedback(null)}
      initialValues={{base_url: settings.base_url || 'https://api.deepseek.com', model: settings.model || 'deepseek-flash',
        persist: !!settings.persist, thinking_depth: settings.thinking_depth ?? 'high'}}>
      <Form.Item name="base_url" label="API 基础地址" rules={[{required: true, whitespace: true}]}
        extra="官方地址：https://api.deepseek.com；不是 api-docs 使用说明网址。程序自动添加 /chat/completions。">
        <Input placeholder="https://api.deepseek.com"/>
      </Form.Item>
      <Form.Item name="model" label="模型名称" rules={[{required: true, whitespace: true}]}
        extra="推荐 deepseek-flash；也可选 deepseek-v4-pro，或输入服务商支持的模型名。">
        <AutoComplete options={['deepseek-flash', 'deepseek-v4-pro'].map(value => ({value}))}/>
      </Form.Item>
      <Form.Item name="thinking_depth" label="思考深度" rules={[{required:true}]}
        extra="Flash 和 Pro 均支持这三个思考档位。保存后从下一条消息生效。">
        <Select options={Object.entries(depthLabels).map(([value, label]) => ({
          value, label: value === 'off' ? label : label + '（' + value + '）',
        }))}/>
      </Form.Item>
      <Form.Item name="api_key" label={settings.has_key ? 'API 密钥（已设置，留空保留）' : 'API 密钥'}
        extra="使用 DeepSeek 开放平台的 API Key；聊天网站的登录密码不能代替。">
        <Input.Password autoComplete="new-password"/>
      </Form.Item>
      <Form.Item name="persist" valuePropName="checked"><Checkbox>保存到操作系统凭据库（默认仅本次会话）</Checkbox></Form.Item>
    </Form>
    {feedback && <Alert style={{marginBottom: 12}} showIcon type={feedback.ok ? 'success' : 'error'} message={feedback.text}/>}
    <Alert type="info" message="各档位均可调用科研工具。结构生成和作业操作由你确认参数卡后执行。"/>
    <p><a href="https://api-docs.deepseek.com/zh-cn/guides/thinking_mode/" target="_blank" rel="noreferrer">官方思考模式说明</a></p>
  </Modal>;
}
