# 捆绑工具目录

Windows 安装包和便携包需要把下列官方程序放到本目录后再打包：

- `flash.exe`：FLASH 1.2.11 Windows 版  
  https://ccb.jhu.edu/software/FLASH/
- `cygwin/bin/cap3.exe` 与 `cygwin/bin/cygwin1.dll`：CAP3 2015-02-11 的 32 位 Cygwin 版  
  https://faculty.sites.iastate.edu/xqhuang/cap3-assembly-program
- `linux/cap3`：CAP3 2015-02-11 的 64 位 Linux 版
- `linux/fastp`：fastp 1.3.3 Linux 版  
  http://opengene.org/fastp/fastp.1.3.3
- `fastp/fastp.exe` 及同目录 DLL：WSL 不可用时的 Windows 回退程序。需要 `libdeflate.dll`、`libgcc_s_seh-1.dll`、`libhwy.dll`、`libisal-2.dll`、`libstdc++-6.dll`、`libwinpthread-1.dll`
- `cutadapt.exe`：cutadapt 5.2  
  https://cutadapt.readthedocs.io/
- `cd-hit-est.exe`：cd-hit-est 4.8.1  
  https://github.com/weizhongli/cdhit

CAP3 仅限非营利使用。放入官方 Windows 文件后，把各文件的 SHA-256 记到 `docs/windows-validation.md`。
