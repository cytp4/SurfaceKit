"""Persistent assistant sessions, including the earlier per-request snapshots."""
from __future__ import annotations
from copy import deepcopy
import time


def message(role, content, response=None):
    item = {'role':role, 'content':str(content), 'created_at':time.time()}
    if role == 'assistant' and response:
        for key in ('runtime', 'events', 'actions'):
            if key in response:
                item[key] = deepcopy(response[key])
    return item


class Conversations:
    def __init__(self, store):
        self.store = store

    def normalize(self, record, updated):
        if record.get('schema_version') == 2:
            return record
        messages = [message(item['role'], item.get('content', ''))
                    for item in record.get('messages', []) if item.get('role') in ('user', 'assistant')]
        response = record.get('response') or {}
        if response.get('content') is not None:
            messages.append(message('assistant', response['content'], response))
        for item in messages:
            item['created_at'] = updated
        return {**record, 'schema_version':2, 'legacy':True, 'messages':messages,
                'title':self.title(messages), 'created_at':updated, 'updated_at':updated, 'status':'ready'}

    @staticmethod
    def title(messages):
        first = next((item['content'] for item in messages if item['role'] == 'user'), '')
        return ' '.join(first.split())[:60] or '新对话'

    def get(self, identifier):
        with self.store.connect() as con:
            row = con.execute("SELECT data,updated FROM objects WHERE kind='conversation' AND id=?", (identifier,)).fetchone()
        if row is None:
            raise ValueError('对话不存在或已删除。')
        import json
        return self.normalize(json.loads(row[0]), row[1])

    def save(self, record):
        record = {**record, 'updated_at':time.time()}
        return self.store.put('conversation', record, id=record.get('id'))

    def create(self, project_id, group, messages=None):
        return self.save({'schema_version':2, 'project_id':project_id, 'group':group,
                          'title':self.title(messages or []), 'messages':messages or [],
                          'created_at':time.time(), 'status':'ready'})

    @staticmethod
    def summary(record):
        return {**{key:record.get(key) for key in ('id','project_id','group','title','created_at','updated_at','status','legacy')},
                'message_count':len(record['messages']),
                'preview':' '.join((record['messages'][-1]['content'] if record['messages'] else '').split())[:120]}

    def listing(self, project_id=None, group=None, query='', offset=0, limit=20):
        import json
        with self.store.connect() as con:
            rows = con.execute("SELECT data,updated FROM objects WHERE kind='conversation' ORDER BY updated DESC,id").fetchall()
        matches = []
        for data, updated in rows:
            record = self.normalize(json.loads(data), updated)
            if project_id and record.get('project_id') != project_id:
                continue
            if group and record.get('group') != group:
                continue
            if query and query.casefold() not in (record['title']+'\n'+'\n'.join(m['content'] for m in record['messages'])).casefold():
                continue
            matches.append(self.summary(record))
        offset, limit = max(0, offset), min(100, max(1, limit))
        return {'items':matches[offset:offset+limit], 'total':len(matches), 'offset':offset, 'limit':limit}

    def delete(self, identifiers):
        identifiers = list(dict.fromkeys(identifiers))
        with self.store.connect() as con:
            for identifier in identifiers:
                con.execute("DELETE FROM objects WHERE kind='conversation' AND id=?", (identifier,))
        return {'deleted_ids':identifiers}
