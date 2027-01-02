"""The end of a program on Windows with Python before 3.13 (see `Lock`)."""

import ctypes
import threading

_k = ctypes.WinDLL("kernel32")
_k.OpenThread.restype = ctypes.c_void_p
_k.WaitForSingleObject.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_k.CloseHandle.argtypes = [ctypes.c_void_p]
_SYNCHRONIZE = 0x00100000


class Lock:
    """An RLock that remembers the threads which have used it, for `wait`.

    Before Python 3.13, `Thread.join()` returns shortly before Windows has ended the thread. If the program ends
    right then, Julia's exit hook stops the thread in Julia's own clean-up of it. Windows runs that with a lock
    held that it needs to end the process: the program would never end."""

    def __init__(self):
        lock = threading.RLock()
        threads = self._threads = []  # (thread, its Windows handle)

        class Seen(threading.local):
            def __init__(self):  # (runs once in each thread)
                for x in [x for x in threads if _k.WaitForSingleObject(x[1], 0) == 0]:  # those that have ended
                    threads.remove(x)
                    _k.CloseHandle(x[1])
                threads.append((threading.current_thread(),
                                _k.OpenThread(_SYNCHRONIZE, False, threading.get_native_id())))
                self.lock = lock

        self._seen = Seen()

    def __enter__(self):
        return self._seen.lock.__enter__()

    def __exit__(self, *args):
        return self._seen.lock.__exit__(*args)

    def wait(self):
        """Waits (10 s at most each) for the threads that are done in Python, but not yet ended in Windows."""
        for thread, handle in self._threads:
            if not thread.is_alive():
                _k.WaitForSingleObject(handle, 10000)
