"""Edit occupations in a running case on its exact attempted-trial clock."""

import csv
import json
import operator
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

from nanokmc_case_output import frame_metadata, publish_events, publish_observed_run, run_metadata
from nanokmc_case_run import failed_run, identify_worker, native_environment, prepare_new
from nanokmc_session import Session


class CaseSession(Session):
    """A native editable session with the manifest's scheduled observations.

    advance_to(k) takes an absolute original attempt index. Scheduled rows
    include all attempts through the target and precede subsequent edits there.
    Closing records the controller's terminal state, including same-time edits.
    """

    def __init__(self, executable, case, result, *, controller=None):
        self._started = perf_counter()
        self._result = Path(result).resolve()
        exe = Path(executable).resolve(strict=True)
        prepared, native = prepare_new(case, self._result, editable=True)
        self._files = ExitStack()
        self._process = None
        try:
            if controller is not None:
                if not isinstance(controller, dict):
                    raise ValueError("controller provenance must be a mapping, e.g. {'name': 'bath', 'seed': 31}")
                controller = json.loads(json.dumps(controller, allow_nan=False))
            identify_worker(exe, prepared)
            super().__init__(exe, native, env=native_environment(exe, native))
            self._receipt = run_metadata(prepared, self._result, native / "log.dat")
            if controller is not None:
                self._receipt["controller"] = controller
            self._sites = prepared["site_count"]
            self._until = self._sites * prepared["model"]["run"]["until"]
            self._scalars = {t * self._sites for t in prepared["schedule"]}
            self._frame_targets = {t * self._sites for t in prepared["frame_targets"]}
            self._schedule = iter(sorted(self._scalars | self._frame_targets))
            self._frame_on_close = prepared["resolved_configuration"]["observe"]["frame_on_unscheduled_close"]
            self._next = next(self._schedule, None)
            self._series = self._files.enter_context(
                (self._result / "observations.csv").open("x", newline="", encoding="utf-8"))
            self._frames = None
            if self._frame_targets:
                self._frames = self._files.enter_context((self._result / "occupations.u8").open("xb"))
                self._receipt["frames"] = dict(frame_metadata(self._sites), actual_attempts=[])
            self._last_frame = None
            self._writer = None
            self._index = 0
            self._attempt = 0
            self._last = None
            self._edited = False
            self.advance_to(0)
        except BaseException as error:
            self._discard()
            self._files.close()
            failed_run(self._result, error)
            raise

    def advance_to(self, attempt):
        target = operator.index(attempt)
        if not self._attempt <= target <= self._until:
            raise ValueError(f"advance_to requires an absolute attempt in [{self._attempt}, {self._until}]")
        while self._next is not None and self._next <= target:
            super().advance_to(self._next)
            self._attempt = self._next
            if self._next in self._frame_targets:
                self._snapshot()
            if self._next in self._scalars:
                self._observe("scheduled", self._next // self._sites)
            self._next = next(self._schedule, None)
        if target != self._attempt:
            super().advance_to(target)
            self._attempt = target

    def apply(self, changes):
        edits = list(changes)
        super().apply(edits)
        if edits:
            self._edited = True
            self._last_frame = None

    def _snapshot(self):
        offset = self._frames.tell()
        for start in range(0, self._sites, 8192):
            self._frames.write(bytes(self.read(range(start, min(start + 8192, self._sites)))))
        self._receipt["frames"]["actual_attempts"].append(self._attempt)
        self._last_frame = (self._attempt, offset)

    def _observe(self, order, target):
        stats = self.stats()
        row = dict(observation_index=self._index, observation_phase=order, target_mcs=target,
                   actual_mcs=stats["attempt"] / self._sites, actual_attempts=stats["attempt"],
                   accepted_exchanges=stats["accepted"], selected_proposals=stats["selected"],
                   eligible_edges=stats["eligible"])
        if self._receipt["model"]["exchange"]["allowed"] == "all_unlike":
            row["unlike_edges"] = stats["eligible"]
        row.update({f"count_{label}": n for label, n in enumerate(self.inventory())})
        if self._frames is not None:
            row["frame_offset_bytes"] = (self._last_frame[1] if self._last_frame is not None
                                         and self._last_frame[0] == self._attempt else None)
        if self._writer is None:
            self._writer = csv.DictWriter(self._series, fieldnames=list(row), lineterminator="\n")
            self._writer.writeheader()
        self._writer.writerow(row)
        self._index += 1
        self._last = row
        self._edited = False

    def close(self):
        if self._process is None:
            return
        try:
            if self._edited or self._last is None or self._last["actual_attempts"] != self._attempt:
                if self._frame_on_close or (self._edited and self._attempt in self._frame_targets
                                            and self._last_frame is None):
                    self._snapshot()
                self._observe("controller_close", None)
            super().close()
            self._files.close()
            if self._receipt["accepted_event_tracking"]:
                publish_events(self._result / "native", self._result, self._receipt, self._last["accepted_exchanges"])
            self._receipt.update(mode="editable_session",
                                 status="completed" if self._attempt == self._until else "stopped",
                                 observation_count=self._index, terminal_observation=self._last,
                                 end_to_end_seconds=perf_counter() - self._started)
            publish_observed_run(self._result, self._receipt)
        except BaseException as error:
            self._discard()
            self._files.close()
            failed_run(self._result, error)
            raise

    def __exit__(self, exc_type, exc, traceback):
        if exc_type is None:
            self.close()
        else:
            self._discard()
            self._files.close()
            failed_run(self._result, exc)
