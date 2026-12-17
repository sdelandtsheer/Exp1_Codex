@echo off
if not defined PYTHON (
    echo Set PYTHON to the full path of the project interpreter. 1>&2
    exit /b 2
)
"%PYTHON%" "%~dp0read_makefile.py" %*
exit /b %errorlevel%
