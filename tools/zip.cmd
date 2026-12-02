@echo off
python "%~dp0archive_adapter.py" zip %*
exit /b %errorlevel%
