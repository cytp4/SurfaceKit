"""Small A-mode control database; project/scientific databases are untouched."""
from __future__ import annotations
import json
from pathlib import Path
import sqlite3
import time
import uuid
from contextlib import contextmanager


class Store:
    def __init__(self,directory):
        self.root=Path(directory).resolve();self.root.mkdir(parents=True,exist_ok=True)
        self.db=self.root/'platform.sqlite'
        with self.connect() as con:
            con.execute('CREATE TABLE IF NOT EXISTS objects (kind TEXT,id TEXT,data TEXT,updated REAL,PRIMARY KEY(kind,id))')
    @contextmanager
    def connect(self):
        con=sqlite3.connect(self.db,timeout=20)
        try:
            yield con
            con.commit()
        except BaseException:
            con.rollback();raise
        finally:con.close()
    def list(self,kind):
        with self.connect() as con:return [json.loads(r[0]) for r in con.execute('SELECT data FROM objects WHERE kind=? ORDER BY updated DESC',(kind,))]

    def register_server(self, data, initialize):
        """Serialize matching and creation across tabs and local app instances."""
        def endpoint(profile):
            return (profile.get('host', '').lower(), profile.get('port', 22),
                    profile.get('username'), profile.get('jump_id') or None)

        with self.connect() as con:
            con.execute('BEGIN IMMEDIATE')
            rows = con.execute("SELECT data FROM objects WHERE kind='server' ORDER BY updated DESC")
            target = endpoint(data)
            found = False
            for (raw,) in rows:
                existing = json.loads(raw)
                if endpoint(existing) != target:
                    continue
                found = True
                if (existing.get('host_key') or '').strip() == data['host_key'].strip():
                    return existing, False
            if found:
                raise ValueError('服务器身份与已保存的主机密钥不一致，请先向管理员核实。')

            # Allocate credentials only for a new ID. Re-adding an account must
            # never reset its pin, runtime, project directory or stored secrets.
            profile = initialize(dict(data, id=uuid.uuid4().hex))
            con.execute('INSERT INTO objects VALUES (?,?,?,?)',
                        ('server', profile['id'], json.dumps(profile, ensure_ascii=False), time.time()))
            return profile, True

    def get(self,kind,id):
        with self.connect() as con:row=con.execute('SELECT data FROM objects WHERE kind=? AND id=?',(kind,id)).fetchone()
        if not row:raise ValueError(f'{kind} not found: {id}')
        return json.loads(row[0])
    def put(self,kind,data,id=None):
        data=dict(data,id=id or data.get('id') or uuid.uuid4().hex)
        with self.connect() as con:con.execute('INSERT OR REPLACE INTO objects VALUES (?,?,?,?)',(kind,data['id'],json.dumps(data,ensure_ascii=False),time.time()))
        return data


class Secrets:
    """Keyring-backed credentials; unavailable keyring falls back to session only."""
    def __init__(self,namespace):self.namespace='surfacekit-web:'+str(namespace);self.memory={}
    def set(self,key,value,persist=False,*,clear_persisted=False):
        if persist:
            try:
                import keyring
                keyring.set_password(self.namespace,key,value)
            except Exception as exc:raise ValueError('系统凭据库保存失败。可取消“记住”后重试，本次运行期间仍可使用该凭据。') from exc
        elif clear_persisted:
            try:
                import keyring
                if keyring.get_password(self.namespace, key) is not None:
                    keyring.delete_password(self.namespace, key)
            except Exception as exc:
                raise ValueError('无法更新系统凭据库中的 SSH 凭据，请检查本机凭据管理器。') from exc
        self.memory[key]=value
    def get(self,key):
        if key in self.memory:return self.memory[key]
        try:
            import keyring
            return keyring.get_password(self.namespace,key)
        except Exception:return None
