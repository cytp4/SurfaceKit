import {useEffect, useMemo, useRef, useState} from 'react';
import {api} from './api';

type Obj = Record<string, any>;
const selectedKey = 'surfacekit.assistant.sessions';
export function rememberConversation(projectId: string, group: string, id: string) {
  try {
    const values = JSON.parse(localStorage.getItem(selectedKey) || '{}');
    values[projectId + ':' + group] = id;
    localStorage.setItem(selectedKey, JSON.stringify(values));
  } catch {}
}
export function assistantView(): Obj {
  try {return JSON.parse(localStorage.getItem('surfacekit.assistant.view') || '{}');} catch {return {};}
}
export function saveAssistantView(value: Obj) {
  try {localStorage.setItem('surfacekit.assistant.view', JSON.stringify(value));} catch {}
}

export default function useAssistantHistory(projectId: string | undefined, group: string) {
  const [session, setSession] = useState<Obj | null>(null);
  const [loading, setLoading] = useState(false), [sending, setSending] = useState(false);
  const [error, setError] = useState(''), [revision, setRevision] = useState(0);
  const context = useRef(''), selected = useRef<string | null>(null);
  context.current = (projectId || '') + ':' + group;
  const load = async (id: string, showLoading = true) => {
    const target = context.current;
    selected.current = id;
    if (showLoading) setLoading(true);
    try {
      const record = await api('/agent/conversations/' + id);
      if (context.current === target && selected.current === id) {
        if (record.project_id !== projectId || record.group !== group) throw new Error('对话与当前项目或模块不符。');
        setSession(record); setError('');
        if (projectId) rememberConversation(projectId, group, id);
      }
    } catch (failure: any) {
      if (context.current === target && selected.current === id) {
        setError(failure.message); setSession(null); selected.current = null;
      }
    } finally {if (context.current === target && (selected.current === id || selected.current === null)) setLoading(false);}
  };
  useEffect(() => {
    const target = context.current;
    setSession(null); selected.current = null; setError(''); setSending(false); setLoading(!!projectId);
    if (!projectId) return;
    (async () => {
      try {
        let values: Obj = {};
        try {values = JSON.parse(localStorage.getItem(selectedKey) || '{}');} catch {}
        let id = values[target];
        if (id === undefined) {
          const result = await api(`/agent/conversations?project_id=${encodeURIComponent(projectId)}&group=${group}&limit=1`);
          id = result.items[0]?.id;
        }
        if (target !== context.current) return;
        if (id) await load(id);
      } catch (failure: any) {if (target === context.current) setError(failure.message);}
      finally {if (target === context.current) setLoading(false);}
    })();
  }, [projectId, group]);
  useEffect(() => {
    if (session?.status !== 'generating' || sending) return;
    const timer = setInterval(() => load(session.id, false), 2000);
    return () => clearInterval(timer);
  }, [session?.id, session?.status, sending, projectId, group]);

  const newConversation = () => {
    selected.current = null; setSession(null); setError(''); setLoading(false); setSending(false);
    if (projectId) rememberConversation(projectId, group, '');
  };
  const send = async (text: string, inputContext: Obj) => {
    if (!projectId || loading || sending || session?.status === 'generating') return false;
    const target = context.current;
    let id = selected.current;
    setSending(true); setError('');
    try {
      if (!id) {
        const created = await api('/agent/conversations', {project_id:projectId, group});
        id = created.id;
        rememberConversation(projectId, group, id!);
        if (target === context.current) {selected.current = id; setSession(created);}
      }
      if (target === context.current && selected.current === id) setSession(old => ({...old, id,
        status:'generating', messages:[...(old?.messages || []), {role:'user', content:text}]}));
      await api('/agent/chat', {project_id:projectId, group, conversation_id:id,
        messages:[{role:'user', content:text}], context:inputContext});
      if (target === context.current && selected.current === id) await load(id!, false);
      return true;
    } catch (failure: any) {
      if (target === context.current && selected.current === id) {
        if (id) await load(id, false);
        setError(failure.message);
      }
      return false;
    } finally {
      if (target === context.current) {setSending(false); setRevision(old => old + 1);}
    }
  };
  const actions = useMemo(() => {
    const messages: Obj[] = session?.messages || [];
    const index = messages.length - 1;
    if (messages[index]?.role !== 'assistant') return [];
    return (messages[index].actions || []).map((action: Obj, actionIndex: number) => ({...action,
      conversation_id:session!.id, message_index:index, action_index:actionIndex}));
  }, [session]);
  const recordTask = async (action: Obj, taskId: string) => {
    setSession(old => !old || old.id !== action.conversation_id ? old : {...old, messages:old.messages.map((item:Obj,index:number) =>
      index !== action.message_index ? item : {...item,actions:item.actions.map((entry:Obj,position:number) =>
        position === action.action_index ? {...entry,task_id:taskId} : entry)})});
    const record = await api(`/agent/conversations/${action.conversation_id}/action-task`, {
      message_index:action.message_index, action_index:action.action_index, task_id:taskId,
    });
    if (selected.current === record.id) setSession(record);
    setRevision(old => old + 1);
  };
  const changed = (deletedIds: string[] = []) => {
    if (selected.current && deletedIds.includes(selected.current)) newConversation();
    else if (selected.current) void load(selected.current, false);
    setRevision(old => old + 1);
  };
  return {session, chat:session?.messages || [], actions, thinking:sending || session?.status === 'generating',
    loading, error, revision, load, send, newConversation, recordTask, changed};
}
