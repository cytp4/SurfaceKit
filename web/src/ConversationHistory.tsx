import {useEffect, useRef, useState} from 'react';
import {App, Button, Checkbox, Drawer, Empty, Input, Pagination, Select, Space, Spin, Tag} from 'antd';
import {api} from './api';

type Obj = Record<string, any>;
export default function ConversationHistory({open, onClose, projects, projectId, groups, activeId, revision, onOpen, onChanged}: {
  open: boolean; onClose: () => void; projects: Obj[]; projectId?: string; groups: Obj; activeId?: string;
  revision: number; onOpen: (record: Obj) => void; onChanged: (deletedIds?: string[]) => void;
}) {
  const {message, modal} = App.useApp();
  const [scope, setScope] = useState('current'), [group, setGroup] = useState('');
  const [query, setQuery] = useState(''), [search, setSearch] = useState('');
  const [page, setPage] = useState(1), [pageSize, setPageSize] = useState(20);
  const [result, setResult] = useState<Obj>({items:[], total:0});
  const [loading, setLoading] = useState(false), [selected, setSelected] = useState<string[]>([]);
  const [refresh, setRefresh] = useState(0);
  const results = useRef<HTMLDivElement>(null);
  useEffect(() => {if (results.current) results.current.scrollTop = 0;}, [result.items]);
  useEffect(() => {setPage(1); setSelected([]);}, [scope, group, query, projectId]);
  useEffect(() => {
    if (!open) return;
    let cancelled = false;
    setLoading(true);
    const params = new URLSearchParams({q:query, offset:String((page-1)*pageSize), limit:String(pageSize)});
    if (scope === 'current' && projectId) params.set('project_id', projectId);
    if (group) params.set('group', group);
    api('/agent/conversations?' + params).then(data => {
      if (cancelled) return;
      setResult(data);
      if (page > Math.max(1, Math.ceil(data.total/pageSize))) setPage(Math.max(1, Math.ceil(data.total/pageSize)));
    }).catch(failure => {if (!cancelled) message.error(failure.message);})
      .finally(() => {if (!cancelled) setLoading(false);});
    return () => {cancelled = true;};
  }, [open, scope, group, query, projectId, page, pageSize, revision, refresh]);
  const remove = (ids: string[]) => modal.confirm({title:`删除 ${ids.length} 条对话？`,
    content:'将删除所选对话的聊天记录。计算任务和项目文件会保留。', okText:'删除对话', okButtonProps:{danger:true},
    cancelText:'取消', onOk:async () => {
      try {
        await api('/agent/conversations/delete', {ids});
        setSelected(old => old.filter(id => !ids.includes(id))); setRefresh(old => old + 1); onChanged(ids);
      } catch (failure: any) {message.error(failure.message); throw failure;}
    }});
  const rename = (item: Obj) => {
    let title = item.title;
    modal.confirm({title:'重命名对话', content:<Input aria-label="对话新标题" defaultValue={title} maxLength={120} onChange={event => {title = event.target.value;}}/>,
      okText:'保存标题', cancelText:'取消', onOk:async () => {
        try {await api(`/agent/conversations/${item.id}/rename`, {title}); setRefresh(old => old + 1); onChanged();}
        catch (failure: any) {message.error(failure.message); throw failure;}
      }});
  };
  const ids: string[] = result.items.map((item: Obj) => item.id);
  return <Drawer open={open} onClose={onClose} title="科研助手 · 历史对话" width={760}
    styles={{body:{display:'flex',flexDirection:'column',overflow:'hidden'}}}>
    <div className="history-controls">
      <Input.Search aria-label="搜索历史对话" value={search} onChange={event => {setSearch(event.target.value);if(!event.target.value)setQuery('');}}
        placeholder="搜索标题或对话内容" allowClear onSearch={value => setQuery(value)}/>
      <Space wrap><Select aria-label="历史项目范围" value={scope} onChange={setScope} options={[
        {value:'current',label:'当前项目'}, {value:'all',label:'全部项目'},
      ]}/><Select aria-label="历史模块筛选" value={group} onChange={setGroup} options={[
        {value:'',label:'全部模块'}, ...Object.entries(groups).map(([value,label]) => ({value,label:String(label)})),
      ]}/></Space>
      <Space wrap><Checkbox checked={!!ids.length && ids.every(id => selected.includes(id))}
        indeterminate={ids.some(id => selected.includes(id)) && !ids.every(id => selected.includes(id))}
        onChange={event => setSelected(old => event.target.checked ? [...new Set([...old,...ids])] : old.filter(id => !ids.includes(id)))}>全选本页</Checkbox>
        <Button danger disabled={!selected.length} onClick={() => remove(selected)}>删除所选 ({selected.length})</Button>
        <span>共 {result.total} 条对话</span></Space>
    </div>
    <div className="history-results" ref={results}><Spin spinning={loading}>
      {!result.items.length && <Empty description="没有符合条件的历史对话"/>}
      {result.items.map((item: Obj, index: number) => {
        const day = new Date(item.updated_at*1000).toLocaleDateString('zh-CN');
        const previous = result.items[index-1];
        const showDate = !previous || new Date(previous.updated_at*1000).toLocaleDateString('zh-CN') !== day;
        return <div key={item.id}>
          {showDate && <h4 className="history-date">{day}</h4>}
          <div className={'history-entry' + (activeId === item.id ? ' current' : '')}>
            <Checkbox aria-label={`选择对话 ${item.title}`} checked={selected.includes(item.id)} onChange={event =>
              setSelected(old => event.target.checked ? [...old,item.id] : old.filter(id => id !== item.id))}/>
            <button className="history-open" onClick={() => {onOpen(item); onClose();}}>
              <b>{item.title}</b><small>{projects.find(project => project.id === item.project_id)?.name || '原项目'} · {groups[item.group] || item.group} · {item.message_count} 条消息</small>
              <span>{item.preview || '尚无消息'}</span>
            </button>
            <Space direction="vertical" size={2}>
              {activeId === item.id && <Tag color="cyan">当前</Tag>}
              <Button size="small" type="text" onClick={() => rename(item)}>重命名</Button>
              <Button size="small" type="text" danger onClick={() => remove([item.id])}>删除</Button>
            </Space>
          </div>
        </div>;
      })}
    </Spin></div>
    <Pagination className="history-pagination" current={page} pageSize={pageSize} total={result.total}
      showSizeChanger pageSizeOptions={[10,20,50]} onChange={(next,size) => {
        setPage(size !== pageSize ? 1 : next); setPageSize(size);
      }} locale={{items_per_page:'条/页'}}/>
  </Drawer>;
}
