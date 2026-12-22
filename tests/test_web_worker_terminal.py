import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from surface_workflow.web import tasks,worker


class WorkerTerminalTests(unittest.TestCase):
    def run_worker(self, operation):
        temporary=tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        # worker.run changes cwd in its own process; restore it in this in-process test.
        self.addCleanup(os.chdir,Path.cwd())
        root=Path(temporary.name)/'project';root.mkdir()
        path=tasks.task_root(root)/('a'*32);path.mkdir()
        tasks.atomic(path/'request.json',{'root':str(root),'operation':'project_info',
            'parameters':{},'allowed_roots':[str(root)]})
        tasks.atomic(path/'status.json',{'id':'a'*32,'status':'queued','operation':'project_info'})
        watchers=[]
        class Thread:
            def __init__(self,*,target,daemon):self.target=target
            def start(self):watchers.append(self.target)
        def fn(project):return operation(path,watchers)
        with patch.object(worker.threading,'Thread',Thread),patch.object(worker,'function',return_value=fn), \
             patch.object(worker.os,'_exit',side_effect=SystemExit(130)) as exit_process, \
             contextlib.redirect_stderr(io.StringIO()):
            worker.run(path)
            if json.loads((path/'status.json').read_text())['status']=='succeeded':
                (path/'cancel').touch();watchers[0]()
                exit_process.assert_not_called()
        return json.loads((path/'status.json').read_text())

    def test_cancelled_state_cannot_be_overwritten_by_error_cleanup(self):
        def cancelled(path,watchers):
            (path/'cancel').touch();watchers[0]()
        self.assertEqual(self.run_worker(cancelled)['status'],'cancelled')

    def test_finished_worker_cannot_be_cancelled_later(self):
        self.assertEqual(self.run_worker(lambda path,watchers:{'ok':True})['status'],'succeeded')
