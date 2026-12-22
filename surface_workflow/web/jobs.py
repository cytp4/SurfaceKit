"""Web presentation adapters for the existing LSF job workflow."""
from __future__ import annotations

import getpass
import os
import re
import shutil
import socket

from surface_workflow.config import WorkflowConfig
from surface_workflow.workflows import jobs


def command_table(query: dict) -> list[dict]:
    """Parse the fixed leading columns and retain the final free-text column."""
    lines = [line.split() for line in str(query.get('output', '')).splitlines() if line.strip()]
    if not lines:
        return []
    headers = lines[0]
    if not headers or headers[0] not in {'QUEUE_NAME', 'HOST_NAME', 'JOBID', 'USER', 'HOST_NAME:'}:
        return []
    return [dict(zip(headers, line.split(None, len(headers) - 1)))
            for line in str(query.get('output', '')).splitlines()[1:]
            if len(line.split()) >= len(headers)]


def queue_snapshot(config: WorkflowConfig | None = None, required_nodes: int | None = None):
    result = jobs.query_lsf_queues_with_recommendation(config, required_nodes=required_nodes)
    recommendations = {row['queue']: row for row in result['recommendations']}
    result['queue_rows'] = [
        {**row, **recommendations.get(row['QUEUE_NAME'], {})}
        for row in command_table(result['query'])
    ]
    result['queried_on'] = socket.gethostname()
    result['user'] = getpass.getuser()
    return result


def user_jobs(username: str | None = None, include_finished: bool = False):
    user = username or getpass.getuser()
    if not re.fullmatch(r'[A-Za-z0-9_.@-]+', user):
        raise ValueError('请填写有效的 LSF 用户名。')
    result = jobs.query_running_vasp_jobs(user)
    if include_finished:
        result['bjobs'] = jobs._run_lsf_command(['bjobs', '-a', '-w', '-u', user])
    result['job_rows'] = command_table(result['bjobs'])
    result['queried_on'] = socket.gethostname()
    return result


def host_status():
    query = jobs._run_lsf_command(['bhosts', '-w'])
    return {'query': query, 'host_rows': command_table(query),
            'queried_on': socket.gethostname()}


def cluster_load():
    query = jobs._run_lsf_command(['lsload', '-w'])
    return {'query': query, 'load_rows': command_table(query),
            'queried_on': socket.gethostname()}


def job_details(job_id: str):
    if not re.fullmatch(r'\d+(?:\[\d+\])?', job_id):
        raise ValueError('请输入一个 LSF 作业编号，例如 12345 或 12345[1]。')
    return {'job_id': job_id, 'details': jobs._run_lsf_command(['bjobs', '-l', job_id]),
            'history': jobs._run_lsf_command(['bhist', '-l', job_id]),
            'output': jobs._run_lsf_command(['bpeek', job_id])}


def environment():
    commands = ('bqueues', 'bhosts', 'bmgroup', 'bjobs', 'busers', 'lsload', 'bsub', 'bkill', 'bhist', 'bpeek')
    return {'host': socket.gethostname(), 'user': getpass.getuser(), 'directory': os.getcwd(),
            'commands': {name: shutil.which(name) for name in commands},
            'LSF_ENVDIR': os.environ.get('LSF_ENVDIR'),
            'LSF_SERVERDIR': os.environ.get('LSF_SERVERDIR')}
