# ADR-0008: Concurrency model ("the UI never freezes")

**Status:** Accepted 2026-11-15

**Decision.**
- **Core:** long operations are `Task` objects (`run(progress, cancel_token) -> result`). They are GUI-agnostic and also usable synchronously from the CLI or a notebook.
- **GUI executor** picks the right worker for the work:

  | Kind of work | Runs in |
  |---|---|
  | NumPy-heavy work that releases the GIL | `QThreadPool` |
  | Pure-Python heavy work (analysis over many frames) | `ProcessPoolExecutor` |
  | External programs (LAMMPS, Packmol, ORCA, xtb, git) | `QProcess` |
  | Open Babel / LAMMPS-lib work | Persistent child worker processes (crash isolation, ADR-0007/0016) |
  | Remote I/O | One asyncio event loop in a dedicated thread (asyncssh), bridged to Qt signals through a thread-safe queue (`RemoteBridge`). The core stays Qt-free (no `qasync` in core) |

- **Results** are delivered to the UI thread with Qt queued signals, never by touching widgets from workers.
- **UI rules:**
  - every task shows inline progress at the place it was started, and can be cancelled;
  - the status bar aggregates running tasks;
  - nothing over 50 ms runs on the UI thread (debug builds log a watchdog warning).
- **Tests:** pytest-qt `qtbot.waitSignal` checks that tasks complete and that the event loop keeps responding during long tasks.
