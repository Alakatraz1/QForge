@echo off
setlocal EnableExtensions EnableDelayedExpansion

REM ============================================================================
REM  QForge — One-Command Launcher (Windows)
REM  Works via double-click or terminal (CMD / PowerShell).
REM  Auto-detects NVIDIA CUDA GPU -> falls back seamlessly to CPU / prebuilt exe.
REM ============================================================================

cd /d "%~dp0"
if not exist "build" mkdir "build"

set "CPU_ONLY=0"
for %%A in (%*) do (
    if /I "%%~A"=="--cpu-only" set "CPU_ONLY=1"
)

set "SRCS=src\main.cpp src\kronecker_engine.cpp src\stride_engine.cpp src\algorithms.cpp src\visualizer.cpp src\live_server.cpp"
set "BIN=build\qforge.exe"
set "BUILT=0"

REM --- 1. Detect Visual Studio Build Tools (MSVC) via vswhere ---
set "VCVARS="
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if exist "%VSWHERE%" (
    for /f "usebackq tokens=*" %%I in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do (
        if exist "%%I\VC\Auxiliary\Build\vcvars64.bat" set "VCVARS=%%I\VC\Auxiliary\Build\vcvars64.bat"
    )
)

REM --- 2. Optional NVIDIA CUDA + MSVC build ---
if "%CPU_ONLY%"=="0" (
    where nvidia-smi >nul 2>nul
    if not errorlevel 1 (
        where nvcc >nul 2>nul
        if not errorlevel 1 (
            if defined VCVARS (
                echo [QForge] NVIDIA GPU + nvcc + MSVC detected. Building CUDA-accelerated binary...
                call "%VCVARS%" >nul 2>nul
                set "GPU_CC="
                for /f "usebackq tokens=*" %%C in (`nvidia-smi --query-gpu=compute_cap --format=csv,noheader`) do (
                    if not defined GPU_CC set "GPU_CC=%%C"
                )
                if defined GPU_CC (
                    set "GPU_CC=!GPU_CC:.=!"
                    set "GPU_CC=!GPU_CC: =!"
                    nvcc -O3 -std=c++17 -arch=sm_!GPU_CC! -DQFORGE_ENABLE_CUDA -Iinclude -c src\cuda_backend.cu -o build\cuda_backend.obj
                    if not errorlevel 1 (
                        cl /nologo /O2 /std:c++20 /EHsc /DQFORGE_ENABLE_CUDA /Iinclude %SRCS% build\cuda_backend.obj /Fe:"%BIN%" /link cudart.lib ws2_32.lib
                        if not errorlevel 1 set "BUILT=1"
                    )
                )
                if "!BUILT!"=="0" echo [QForge] CUDA build unavailable — falling back to pure C++20 CPU engine.
            )
        )
    )
)

REM --- 3. Pure C++20 CPU build via MSVC ---
if "%BUILT%"=="0" (
    where cl >nul 2>nul
    if errorlevel 1 (
        if defined VCVARS call "%VCVARS%" >nul 2>nul
    )
    where cl >nul 2>nul
    if not errorlevel 1 (
        echo [QForge] Building pure C++20 multi-threaded CPU engine with MSVC...
        cl /nologo /O2 /std:c++20 /EHsc /Iinclude %SRCS% /Fe:"%BIN%" /link ws2_32.lib
        if not errorlevel 1 set "BUILT=1"
    )
)

REM --- 4. Pure C++20 CPU build via MinGW g++ ---
if "%BUILT%"=="0" (
    where g++ >nul 2>nul
    if not errorlevel 1 (
        echo [QForge] Building pure C++20 multi-threaded CPU engine with MinGW g++...
        g++ -O3 -std=c++20 -pthread -static -Iinclude %SRCS% -lws2_32 -o "%BIN%"
        if not errorlevel 1 set "BUILT=1"
    )
)

REM --- 5. Pure C++20 CPU build via Clang++ ---
if "%BUILT%"=="0" (
    where clang++ >nul 2>nul
    if not errorlevel 1 (
        echo [QForge] Building pure C++20 multi-threaded CPU engine with Clang++...
        clang++ -O3 -std=c++20 -pthread -Iinclude %SRCS% -lws2_32 -o "%BIN%"
        if not errorlevel 1 set "BUILT=1"
    )
)

REM --- 6. Zero-Compiler Portable Prebuilt Binary Fallback ---
if "%BUILT%"=="0" (
    if exist "bin\qforge-win-x64.exe" (
        echo [QForge] No C++ compiler installed — running portable prebuilt binary!
        set "BIN=bin\qforge-win-x64.exe"
        set "BUILT=1"
    )
)

if "%BUILT%"=="0" (
    echo [QForge] ERROR: No C++20 compiler found and bin\qforge-win-x64.exe is missing.
    echo Download the prebuilt Windows executable from GitHub Releases, or install:
    echo   winget install BrechtSanders.WinLibs.POSIX.UCRT
    goto :finish
)

set "SKIP_SERVE=0"
for %%A in (%*) do (
    if /I "%%~A"=="--no-serve" set "SKIP_SERVE=1"
    if /I "%%~A"=="--no-report" set "SKIP_SERVE=1"
    if /I "%%~A"=="--verify" set "SKIP_SERVE=1"
    if /I "%%~A"=="--demo" set "SKIP_SERVE=1"
    if /I "%%~A"=="--bench" set "SKIP_SERVE=1"
    if /I "%%~A"=="--qasm" set "SKIP_SERVE=1"
    if /I "%%~A"=="--help" set "SKIP_SERVE=1"
    if /I "%%~A"=="-h" set "SKIP_SERVE=1"
    if /I "%%~A"=="--serve" set "SKIP_SERVE=1"
    if /I "%%~A"=="--serve-only" set "SKIP_SERVE=1"
)

echo [QForge] Launching %BIN%...
echo.
if "%SKIP_SERVE%"=="0" (
    "%BIN%" %* --serve --open-browser
) else (
    "%BIN%" %*
)

:finish
echo %cmdcmdline% | find /i "/c" >nul
if not errorlevel 1 (
    echo.
    pause
)
endlocal
