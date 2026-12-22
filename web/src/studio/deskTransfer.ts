import type { Preview } from './StructureStart';

export type Transfer = {
  input: Preview;
  projectName?: string;
  name?: string;
  note?: string;
};

// Transient same-origin transfer. No POSCAR, task name or notes in the URL or storage.
export function sendToDesk(space: string, data: Transfer, project = '') {
  const handoff = crypto.randomUUID();
  const bus = new BroadcastChannel('surfacekit.desk.' + handoff);
  const tab = window.open('/?' + new URLSearchParams({ structures: '1', space, project, handoff }), '_blank');
  if (!tab) {
    bus.close();
    return false;
  }
  tab.opener = null;
  const timer = window.setTimeout(() => bus.close(), 30000);
  bus.onmessage = (event) => {
    if (event.data !== 'ready') return;
    bus.postMessage(data);
    window.clearTimeout(timer);
    bus.close();
  };
  return true;
}

export function receiveInDesk(handoff: string, accept: (data: Transfer) => void, timeout: () => void) {
  const bus = new BroadcastChannel('surfacekit.desk.' + handoff);
  const timer = window.setTimeout(() => {
    bus.close();
    timeout();
  }, 15000);
  bus.onmessage = (event) => {
    window.clearTimeout(timer);
    bus.close();
    accept(event.data);
  };
  bus.postMessage('ready');
  return () => {
    window.clearTimeout(timer);
    bus.close();
  };
}
