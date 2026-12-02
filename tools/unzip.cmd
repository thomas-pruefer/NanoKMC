@echo off
python "%~dp0archive_adapter.py" unzip %*
exit /b %errorlevel%
