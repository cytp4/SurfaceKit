import {api} from './api';

const snapshots = new Map<string, {value:unknown; fetched:number}>();
const pending = new Map<string, Promise<unknown>>();
const freshness = 5000;

export function cachedDirectory<T>(url: string): T | undefined {
  return snapshots.get(url)?.value as T | undefined;
}

// Only the first directory page is retained across reloads in this tab.
export function cachedProjectRoot<T>(project: string): T | undefined {
  try {
    const snapshot = JSON.parse(sessionStorage.getItem('surfacekit.project-root.'+project) || 'null');
    if (snapshot && Date.now()-snapshot.fetched<10*60*1000 && Array.isArray(snapshot.value?.entries))
      return snapshot.value;
  } catch {}
}

export function rememberProjectRoot(project: string, value: unknown) {
  try {
    sessionStorage.setItem('surfacekit.project-root.'+project,JSON.stringify({value,fetched:Date.now()}));
  } catch {}
}

export function readDirectory<T>(url: string, refresh=false): Promise<T> {
  const cached = snapshots.get(url);
  if (!refresh && pending.has(url)) return pending.get(url) as Promise<T>;
  if (!refresh && cached && Date.now()-cached.fetched<freshness) return Promise.resolve(cached.value as T);
  const request = api(url).then(value=>{
    if (pending.get(url)===request) {
      snapshots.delete(url);
      if (!value.listing_error) snapshots.set(url,{value,fetched:Date.now()});
      if (snapshots.size>64) snapshots.delete(snapshots.keys().next().value!);
    }
    return value;
  }).finally(()=>{
    if (pending.get(url)===request) pending.delete(url);
  });
  pending.set(url,request);
  return request as Promise<T>;
}
