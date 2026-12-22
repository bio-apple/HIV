# 为 CAP3 同时附带 Cygwin 与 WSL

状态：已废止。流程不再使用 CAP3，也不再附带 Cygwin。WSL 仍可用于运行 Linux 版 fastp。

CAP3 没有可直接分发的官方 64 位原生 Windows 程序：官网 Windows 包依赖 32 位 Cygwin，64 位官方包是 Linux 程序。我们曾决定在安装包中同时附带 32 位 Cygwin 运行库与 WSL 路径，运行时优先使用 WSL 中的 64 位 Linux 版 CAP3，WSL 不可用时再回退到 Cygwin 版。这样做是为了在用户机器上尽量跑官方 64 位 CAP3，同时在无法启用 WSL 时仍能完成组装。

## Considered Options

- 只附带 Cygwin，安装更简单，但只能跑官网 32 位 Cygwin 版 CAP3
- 只附带 WSL，能跑 64 位 Linux 版 CAP3，但启用 WSL 需要管理员权限且常常需要重启
- 向作者索取源码后自行编译 64 位原生 `cap3.exe`，当前拿不到公开源码
- 同时附带两套运行环境，运行时自动选择

## Consequences

- 安装包体积和安装流程都会比单运行时更大
- 程序必须检测两套环境，并在界面中显示实际使用的那一套
- 用户拒绝安装 WSL 时，分析仍可通过 Cygwin 继续
