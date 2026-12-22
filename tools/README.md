# 捆绑工具目录

Windows 安装包和便携包需要把下列官方程序放到本目录后再打包：

- `flash.exe`：FLASH 1.2.11 官方 Windows 程序  
  https://ccb.jhu.edu/software/FLASH/
- `linux/fastp`：fastp 1.3.3 官方 Linux 程序，安装时复制到 Ubuntu 的 `/opt/hiv-amplicon/fastp`  
  http://opengene.org/fastp/fastp.1.3.3
- `fastp/fastp.exe` 以及同目录 DLL：WSL 不可用时的 Windows 回退程序。需要 `libdeflate.dll`、`libgcc_s_seh-1.dll`、`libhwy.dll`、`libisal-2.dll`、`libstdc++-6.dll`、`libwinpthread-1.dll`
- `cutadapt.exe`：cutadapt 5.2，用于去引物。可用 `pip install cutadapt==5.2` 安装后复制生成的程序。  
  https://cutadapt.readthedocs.io/
- `cd-hit-est.exe`：cd-hit-est 4.8.1，用于去冗余。  
  https://github.com/weizhongli/cdhit

fastp 和 cutadapt 使用 MIT 许可。
