# CAP3 在 Windows 上的运行方式

CAP3 没有官方 64 位原生 Windows 程序。官网 Windows 包依赖 32 位 Cygwin，64 位官方包是 Linux 程序。

安装包同时附带 32 位 Cygwin 运行库和 Linux 版 CAP3。运行时优先使用 WSL / Ubuntu 24.04 中的 64 位 Linux 版 CAP3；WSL 不可用时使用 Cygwin 版 CAP3。界面显示当前实际使用的那一套。

Linux 版 CAP3 安装后位于 Ubuntu 的 `/opt/hiv-amplicon/cap3`。Cygwin 版位于程序目录的 `tools/cygwin/bin/cap3.exe`，并依赖同目录的 `cygwin1.dll`。
