@echo off
setlocal EnableExtensions
set "PAPER_FLAG=OFF"
if /I "%~1"=="paper" set "PAPER_FLAG=ON"
if not "%~1"=="" if /I not "%~1"=="paper" (
  echo Usage: scripts\windows\build_and_test.bat [paper]
  exit /b 2
)
set "UCRT=C:\msys64\ucrt64\bin"
if not exist "%UCRT%\cmake.exe" set "UCRT=D:\msys64\ucrt64\bin"
if not exist "%UCRT%\cmake.exe" (
  echo MSYS2 UCRT64 CMake not found under C:\msys64 or D:\msys64.
  exit /b 2
)
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0..\..\..\tools\test.ps1" -UcrtBin "%UCRT%" -PaperBuild "%PAPER_FLAG%"
exit /b %ERRORLEVEL%
