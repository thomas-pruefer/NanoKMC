"""Observed Windows process-tree RSS during the public CLI; no worker instrumentation."""
import ctypes
from ctypes import wintypes
import os

class MemoryStatus(ctypes.Structure):
    _fields_ = [("length",wintypes.DWORD),("load",wintypes.DWORD)] + [(n,ctypes.c_ulonglong) for n in
        ("total_physical","available_physical","total_page","available_page","total_virtual","available_virtual","available_extended")]


def host_memory():
    if os.name!="nt":
        return {}
    s = MemoryStatus()
    s.length = ctypes.sizeof(s)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s)):
        return {}
    return {"total_physical_bytes":s.total_physical,"available_physical_bytes":s.available_physical}


class Entry(ctypes.Structure):
    _fields_=[("size",wintypes.DWORD),("usage",wintypes.DWORD),("pid",wintypes.DWORD),
              ("heap",ctypes.c_size_t),("module",wintypes.DWORD),("threads",wintypes.DWORD),
              ("parent",wintypes.DWORD),("priority",wintypes.LONG),("flags",wintypes.DWORD),("exe",wintypes.WCHAR*260)]

class Memory(ctypes.Structure):
    _fields_=[("size",wintypes.DWORD),("page_faults",wintypes.DWORD)]+[(n,ctypes.c_size_t) for n in
        ("peak_ws","ws","peak_pool_paged","pool_paged","peak_pool_nonpaged","pool_nonpaged","pagefile","peak_pagefile")]


class Monitor:
    def __init__(self):
        self.peak_sampled_tree = 0
        self.peak_process = {}
        self.samples = 0

    def observe(self, root_pid):
        if os.name!="nt":
            return
        k = ctypes.windll.kernel32
        k.CreateToolhelp32Snapshot.restype = wintypes.HANDLE
        k.OpenProcess.restype = wintypes.HANDLE
        snap = k.CreateToolhelp32Snapshot(2,0)
        if snap == ctypes.c_void_p(-1).value:
            return
        entry = Entry()
        entry.size = ctypes.sizeof(entry)
        lookup = {}
        try:
            ok=k.Process32FirstW(wintypes.HANDLE(snap),ctypes.byref(entry))
            while ok:
                lookup[int(entry.pid)]=(int(entry.parent),str(entry.exe).lower())
                ok=k.Process32NextW(wintypes.HANDLE(snap),ctypes.byref(entry))
        finally:
            k.CloseHandle(wintypes.HANDLE(snap))
        pids={root_pid}
        while True:
            extra={pid for pid,(parent,_) in lookup.items() if parent in pids and pid not in pids}
            if not extra:
                break
            pids |= extra
        total=0
        for pid in pids:
            proc=k.OpenProcess(0x410,False,pid)
            if not proc:
                continue
            try:
                m=Memory()
                m.size=ctypes.sizeof(m)
                if ctypes.windll.psapi.GetProcessMemoryInfo(wintypes.HANDLE(proc),ctypes.byref(m),m.size):
                    total+=m.ws
                    executable=lookup.get(pid,(0,"unknown"))[1]
                    self.peak_process[executable]=max(m.peak_ws,self.peak_process.get(executable,0))
            finally:
                k.CloseHandle(wintypes.HANDLE(proc))
        self.peak_sampled_tree=max(self.peak_sampled_tree,total)
        self.samples+=1

    def result(self):
        return dict(sample_interval_seconds=0.25, samples=self.samples, sampled_tree_peak_working_set_bytes=self.peak_sampled_tree,
                    per_executable_max_process_peak_working_set_bytes=self.peak_process,
                    interpretation="Tree sums count shared pages per process and are sampled. Per-process peak is the OS high-water mark observed while the process was live.")

