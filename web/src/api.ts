export class ApiError extends Error {
  constructor(message: string, readonly code?: string) { super(message); }
}

export async function api(path:string, data?:unknown) {
  const response=await fetch('/api'+path,{method:data===undefined?'GET':'POST',headers:data===undefined?{}:{'Content-Type':'application/json'},body:data===undefined?undefined:JSON.stringify(data)});
  const value=await response.json();if(!response.ok)throw new ApiError(typeof value.detail==='string'?value.detail:JSON.stringify(value.detail||value),value.code);return value;
}
export const defaults=(schema:any)=>Object.fromEntries(Object.entries(schema.properties||{}).filter(([k,v]:any)=>v.default!==undefined&&v.default!==null).map(([k,v]:any)=>[k,v.default]));
export const formatBytes=(n:number)=>n>1048576?(n/1048576).toFixed(1)+' MB':n>1024?(n/1024).toFixed(1)+' KB':n+' B';
