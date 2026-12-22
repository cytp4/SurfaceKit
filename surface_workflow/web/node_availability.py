"""Combine LSF queue membership, slot counters and load for a read-only snapshot."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import getpass
import math
import os
import re
import socket
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from surface_workflow.config import WorkflowConfig
from surface_workflow.scheduler import lsf_queue_layout, resolve_lsf_resources
from surface_workflow.workflows.jobs import _run_lsf_command


class NodeDemand(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)

    mode: Literal['whole', 'half', 'cores'] = 'whole'
    nodes: int = Field(default=1, ge=1, le=1024)
    cores: int = Field(default=24, ge=1, le=65536)
    memory_gib: float | None = Field(default=None, gt=0)


def _table(output, first_column):
    headers = []
    for line in output.splitlines():
        values = line.split()
        if values and values[0].upper() == first_column:
            headers = [name.upper() for name in values]
        elif headers and len(values) >= len(headers):
            yield dict(zip(headers, values))


def _integer(value):
    return int(value) if value and value.isascii() and value.isdecimal() else None


def _decimal(value):
    try:
        number = float(value)
    except (ValueError, TypeError):
        return None
    return number if math.isfinite(number) and number >= 0 else None


def _memory_gib(value):
    match = re.fullmatch(r'(\d+(?:\.\d+)?)([KMGTPE]?)(?:i?B)?', value or '', re.IGNORECASE)
    if not match:
        return None
    scale = {'': -1, 'K': -2, 'M': -1, 'G': 0, 'T': 1, 'P': 2, 'E': 3}
    amount = float(match[1]) * 1024.0 ** scale[match[2].upper()]
    return amount if math.isfinite(amount) else None


_HOST_SELECTOR = re.compile(r'~?[\w.-]+/?(?:\+\d*)?', re.ASCII)
_HOST_LIST_TOKEN = re.compile(r'~?[\w.@/-]+(?:[+!]\d*)?', re.ASCII)


def _host_lists(output, header, *, groups=False):
    """Read HOSTS fields and their wrapped continuation lines."""
    lists = {}
    current = None
    reading = False
    for line in output.splitlines():
        if match := header.match(line):
            current = match[1].rstrip('/').casefold()
            reading = groups
            if groups:
                lists[current] = match[2].split()
        elif current and not groups and (match := re.match(r'^\s*HOSTS:\s*(.*)$', line)):
            lists[current] = match[1].split()
            reading = True
        elif reading:
            tokens = line.split()
            if not tokens or not line[0].isspace() or not all(_HOST_LIST_TOKEN.fullmatch(t) for t in tokens):
                reading = False
            else:
                lists[current].extend(tokens)
    return lists


def _members(tokens, hosts, groups, parents=frozenset()):
    included, excluded, unresolved = set(), set(), set()
    others = False
    for token in tokens:
        selector = token.lstrip('~').split('+', 1)[0]
        name = selector.rstrip('/').casefold()
        negative = token.startswith('~')
        if not _HOST_SELECTOR.fullmatch(token) or name == 'allremote':
            unresolved.add(token)
        elif name == 'others' and not negative:
            others = True
        elif name == 'all':
            (excluded if negative else included).update(hosts)
        elif name in hosts and not selector.endswith('/'):
            (excluded if negative else included).add(name)
        elif name in groups and name not in parents:
            members, unknown = _members(groups[name], hosts, groups, parents | {name})
            (excluded if negative else included).update(members)
            unresolved.update(unknown)
        else:
            unresolved.add(token)
    if others:
        included.update(hosts)
    elif excluded and not included and all(t.startswith('~') for t in tokens):
        unresolved.update(tokens)
    return included - excluded, unresolved


def _request_for_queue(config, name, demand):
    capacity = config.queue_cores.get(name)
    if capacity is None:
        return None
    layout = lsf_queue_layout(name, capacity)
    if (demand.mode == 'whole' and layout == 'cores'
            or demand.mode == 'half' and layout != 'whole_or_half'
            or demand.mode == 'cores' and layout != 'cores'):
        return None
    try:
        resources = resolve_lsf_resources(
            config, name, .5 if demand.mode == 'half' else demand.nodes if demand.mode == 'whole' else 1,
            cores=demand.cores if demand.mode == 'cores' else None,
        )
    except ValueError:
        return None
    return resources.ptile, resources.total_cores, math.ceil(resources.nodes)


def _rank_node(node):
    return (node['free_slots'], node['cpu_percent'] if node['cpu_percent'] is not None else math.inf,
            node['load_1m'] if node['load_1m'] is not None else math.inf, node['host'])


def _recommend(queue, nodes, request, demand):
    if request is None:
        return None, 'queue_layout'
    per_host, total, count = request
    if queue['status'].casefold() != 'open:active':
        return None, 'queue_closed'
    if not queue['membership_known']:
        return None, 'membership_unknown'
    if (queue['max_per_user'] is not None and total > queue['max_per_user']
            or queue['max_per_host'] is not None and per_host > queue['max_per_host']
            or queue['max_slots'] is not None and total > queue['max_slots']
            or queue['queue_free_slots'] is not None and total > queue['queue_free_slots']):
        return None, 'queue_limit'
    fitting_slots = [
        node for node in nodes
        if node['available_slots'] is not None and node['available_slots'] >= per_host
        and (node['user_slot_limit'] is None or node['user_slot_limit'] >= per_host)
    ]
    if len(fitting_slots) < count:
        return None, 'slots'
    candidates = sorted((
        node for node in fitting_slots if demand.memory_gib is None
        or node['memory_gib'] is not None and node['memory_gib'] >= demand.memory_gib
    ), key=_rank_node)
    if len(candidates) < count:
        return None, 'memory'
    return {
        'queue': queue['queue'], 'slots_per_host': per_host, 'total_slots': total,
        'nodes': [node['host'] for node in candidates[:count]],
        'candidate_count': len(candidates), 'pending_jobs': queue['pending_jobs'],
    }, None


def summarize(config, demand, queries):
    """Compute exact host membership where LSF provided enough information."""
    outputs = {key: result['output'] if result['status'] == 'ok' else ''
               for key, result in queries.items()}
    warnings = [key for key, result in queries.items() if result['status'] != 'ok']
    loads = {row['HOST_NAME'].casefold(): row for row in _table(outputs['load'], 'HOST_NAME')}
    hosts = {}
    for row in _table(outputs['hosts'], 'HOST_NAME'):
        name = row['HOST_NAME'].casefold()
        load = loads.get(name, {})
        maximum, occupied = _integer(row.get('MAX')), _integer(row.get('NJOBS'))
        free = max(0, maximum - occupied) if maximum is not None and occupied is not None else None
        status = row.get('STATUS', 'unknown')
        available = status.casefold() == 'ok'
        full = free == 0 and (available or status.casefold() == 'closed_full')
        hosts[name] = {
            'host': row['HOST_NAME'], 'queues': [], 'status': status,
            'max_slots': maximum, 'occupied_slots': occupied, 'free_slots': free,
            'available_slots': free if available else 0,
            'state': ('full' if full else 'blocked' if not available else 'unknown' if free is None
                      else 'idle' if occupied == 0 else 'partial'),
            'user_slot_limit': _integer(row.get('JL/U')),
            'cpu_percent': _decimal(load.get('UT', '').lstrip('*').removesuffix('%')),
            'memory_gib': _memory_gib(load.get('MEM', '').lstrip('*')),
            'load_1m': _decimal(load.get('R1M', '').lstrip('*')),
        }
    lists = _host_lists(outputs['queue_hosts'], re.compile(r'^\s*QUEUE:\s*(\S+)'))
    groups = _host_lists(outputs['groups'], re.compile(r'^(\S+)\s+(.*)$'), groups=True)
    groups.pop('group_name', None)
    queues, recommendations, active_hosts = [], [], set()
    for row in _table(outputs['queues'], 'QUEUE_NAME'):
        name = row['QUEUE_NAME']
        tokens = lists.get(name.casefold(), [])
        members, unknown = _members(tokens, hosts, groups)
        nodes = [hosts[member] for member in sorted(members)]
        for node in nodes:
            node['queues'].append(name)
        status = row.get('STATUS', 'unknown')
        if status.casefold() == 'open:active':
            active_hosts.update(members)
        maximum = _integer(row.get('MAX'))
        counters = [_integer(row.get(key)) for key in ('RUN', 'SUSP', 'RSV')]
        queue = {
            'queue': name, 'status': status, 'hosts': len(nodes),
            'membership_known': bool(tokens and hosts) and not unknown,
            'unresolved_hosts': sorted(unknown),
            'idle_hosts': sum(node['state'] == 'idle' for node in nodes),
            'partial_hosts': sum(node['state'] == 'partial' for node in nodes),
            'free_slots': sum(node['available_slots'] or 0 for node in nodes),
            'max_slots': maximum, 'max_per_user': _integer(row.get('JL/U')),
            'max_per_host': _integer(row.get('JL/H')), 'pending_jobs': _integer(row.get('PJOBS')),
            'queue_free_slots': (max(0, maximum - sum(counters))
                                 if maximum is not None and None not in counters else None),
        }
        request = _request_for_queue(config, name, demand)
        match, reason = _recommend(queue, nodes, request, demand)
        queue['requested_slots_per_host'] = request[0] if request else None
        queue['reason'] = reason
        queues.append(queue)
        if match:
            recommendations.append(match)
    recommendations.sort(key=lambda row: (
        row['total_slots'], row['pending_jobs'] if row['pending_jobs'] is not None else math.inf,
        row['queue'],
    ))
    visible_hosts = [node for node in hosts.values() if node['queues']]
    visible_hosts.sort(key=lambda node: (-(node['available_slots'] or 0), node['host']))
    active = [hosts[name] for name in active_hosts]
    return {
        'demand': demand.model_dump(), 'warnings': warnings, 'queues': queues,
        'nodes': visible_hosts, 'recommendations': recommendations,
        'totals': {
            'queues': len(queues), 'hosts': len(visible_hosts),
            'idle_hosts': sum(node['state'] == 'idle' for node in active),
            'partial_hosts': sum(node['state'] == 'partial' for node in active),
            'free_slots': sum(node['available_slots'] or 0 for node in active),
        },
    }


def query_node_availability(config: WorkflowConfig, demand: NodeDemand):
    user = getpass.getuser()
    commands = {
        'queues': ['bqueues', '-w', '-u', user],
        'queue_hosts': ['bqueues', '-l', '-u', user],
        'hosts': ['bhosts', '-w', '-X'],
        'groups': ['bmgroup', '-w'],
        'load': ['lsload', '-w'],
    }
    env = {**os.environ, 'LC_ALL': 'C'}
    with ThreadPoolExecutor(max_workers=len(commands)) as pool:
        pending = {key: pool.submit(_run_lsf_command, command, env=env)
                   for key, command in commands.items()}
        queries = {key: task.result() for key, task in pending.items()}
    return {**summarize(config, demand, queries), 'queries': queries, 'user': user,
            'queried_on': socket.gethostname(), 'queried_at': datetime.now(timezone.utc).isoformat()}
