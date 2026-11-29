"""A private Windows Job Object for CTest and its descendants."""
import ctypes
from ctypes import wintypes


class Job:
    def __init__(self):
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        def function(name, result, *args):
            fn=getattr(kernel,name)
            fn.argtypes,fn.restype=args,result
            return fn
        handle,word,flag=wintypes.HANDLE,wintypes.DWORD,wintypes.BOOL
        create=function("CreateJobObjectW",handle,ctypes.c_void_p,wintypes.LPCWSTR)
        self.assign=function("AssignProcessToJobObject",flag,handle,handle)
        self.open=function("OpenProcess",handle,word,flag,word)
        self.release=function("CloseHandle",flag,handle)
        self.terminate=function("TerminateJobObject",flag,handle,wintypes.UINT)
        self.handle=create(None,None)
        if not self.handle: raise ctypes.WinError(ctypes.get_last_error())

    def attach(self,pid):
        process=self.open(0x0100 | 0x0001,False,pid)  # SET_QUOTA | TERMINATE
        if not process: raise ctypes.WinError(ctypes.get_last_error())
        try:
            if not self.assign(self.handle,process): raise ctypes.WinError(ctypes.get_last_error())
        finally:
            self.release(process)

    def stop(self):
        if not self.terminate(self.handle,1): raise ctypes.WinError(ctypes.get_last_error())

    def close(self):
        self.release(self.handle)
