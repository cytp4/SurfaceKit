import {useEffect, useState} from 'react';
import {Alert, Button, Input, List, Modal, Space, Typography} from 'antd';
import {FolderOpenOutlined, FolderOutlined} from '@ant-design/icons';
import {api} from './api';

type Listing = {path: string; parent: string; total: number; entries: {name: string; path: string}[]};
export default function RemoteDirectoryPicker({serverId, value, onChange}: {
  serverId: string; value?: string; onChange?: (path: string) => void;
}) {
  const [open, setOpen] = useState(false);
  const [path, setPath] = useState('');
  const [listing, setListing] = useState<Listing>();
  const [offset, setOffset] = useState(0);
  const [name, setName] = useState('');
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState('');
  const initial = value || '~';
  useEffect(() => {setListing(undefined); setOpen(false);}, [serverId]);

  async function browse(next: string, nextOffset = 0) {
    setBusy(true); setError('');
    try {
      const result = await api(`/servers/${serverId}/directories`, {path: next, offset: nextOffset});
      setListing(result); setPath(result.path); setOffset(nextOffset); setName('');
    } catch (problem) {setError(problem instanceof Error ? problem.message : String(problem));}
    finally {setBusy(false);}
  }
  async function create() {
    if (!listing) return;
    setBusy(true); setError('');
    try {
      const result = await api(`/servers/${serverId}/directories`, {path: listing.path, new_directory: name.trim()});
      await browse(result.path);
    } catch (problem) {setError(problem instanceof Error ? problem.message : String(problem)); setBusy(false);}
  }
  return <>
    <Button icon={<FolderOpenOutlined/>} style={{marginBottom: 12}}
      onClick={() => {setOpen(true); setPath(initial); void browse(initial);}}>浏览服务器目录</Button>
    <Modal open={open} title="选择远程工作目录" width={680} onCancel={() => !busy && setOpen(false)}
      okText="使用当前目录" okButtonProps={{disabled: busy || !listing}}
      onOk={() => {if (listing) {onChange?.(listing.path); setOpen(false);}}}>
      <Space.Compact block style={{marginBottom: 12}}>
        <Input aria-label="服务器目录路径" value={path} disabled={busy} onChange={event => setPath(event.target.value)}
          onPressEnter={() => void browse(path)}/>
        <Button disabled={busy} onClick={() => void browse(path)}>进入目录</Button>
      </Space.Compact>
      {error && <Alert showIcon type="error" message={error}/>}
      {listing && <>
        <Typography.Paragraph>{listing.path}</Typography.Paragraph>
        <Button disabled={busy || listing.path === listing.parent} onClick={() => void browse(listing.parent)}>上一级</Button>
        <List loading={busy} size="small" dataSource={listing.entries}
          style={{maxHeight: 320, overflow: 'auto'}} renderItem={item => <List.Item>
            <Button type="link" disabled={busy} icon={<FolderOutlined/>} onClick={() => void browse(item.path)}>{item.name}</Button>
          </List.Item>}/>
        {listing.total > 100 && <Space>
          <Button disabled={busy || offset === 0} onClick={() => void browse(listing.path, Math.max(0, offset - 100))}>上一页</Button>
          <span>{offset + 1}–{Math.min(offset + 100, listing.total)} / {listing.total}</span>
          <Button disabled={busy || offset + 100 >= listing.total} onClick={() => void browse(listing.path, offset + 100)}>下一页</Button>
        </Space>}
        <Space.Compact block style={{marginTop: 12}}>
          <Input aria-label="新建目录名称" placeholder="新文件夹名称" value={name} disabled={busy} onChange={event => setName(event.target.value)}/>
          <Button disabled={busy || !name.trim()} onClick={() => void create()}>新建并进入</Button>
        </Space.Compact>
      </>}
    </Modal>
  </>;
}
