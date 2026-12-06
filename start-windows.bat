@echo off
setlocal
cd /d "%~dp0"
if not exist "static\runtime\manifest.json" (
  python -B install-runtime.py
  if errorlevel 1 goto fail
)
python -B server.py %*
if errorlevel 1 goto fail
exit /b 0
:fail
echo Startup failed. Python 3.11+ and Internet access for first-time runtime setup are required.
pause
exit /b 1
