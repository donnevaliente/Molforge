"""Remote clusters: SSH/SFTP sessions, cluster profiles, auto-detection, SLURM/PBS jobs (ADR-0009, ADR-0018).

Qt-free. Network I/O runs on one asyncio loop in a background thread (``loop.py``); callers use
blocking wrappers or futures, and every interactive question (password, MFA prompt, host-key
fingerprint) goes through a ``Prompter`` the caller supplies (a GUI dialog, a CLI prompt, a test).
"""
