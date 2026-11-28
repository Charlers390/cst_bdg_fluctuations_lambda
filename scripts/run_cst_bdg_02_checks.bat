@echo off
rem Runs the five D:\cst_bdg_02 scripts with the Python 3.9.7 install and logs everything.
rem Usage: double-click, or run from any terminal.
rem Log:   D:\cst_bdg_fluctuations_lambda\data\cst_bdg_02_script_runs.log
setlocal EnableDelayedExpansion
set "PY=D:\Program Files (x86)\python-3.9.7\python.exe"
set "LOG=D:\cst_bdg_fluctuations_lambda\data\cst_bdg_02_script_runs.log"
if not exist "%PY%" (
  echo Python not found at "%PY%". Edit the PY line in this file.
  pause
  exit /b 1
)
pushd "D:\cst_bdg_02"
> "%LOG%" echo ===== run started %DATE% %TIME%
"%PY%" -c "import sys, sympy, mpmath; print('python', sys.version.split()[0], 'sympy', sympy.__version__, 'mpmath', mpmath.__version__)" >> "%LOG%" 2>&1
for %%S in (check_errata.py certify_timelike.py task1_uniform.py task1_endpoint_moments.py task1_finite_bulk.py) do (
  >> "%LOG%" echo.
  >> "%LOG%" echo ===== %%S  start !TIME!
  "%PY%" -B %%S >> "%LOG%" 2>&1
  >> "%LOG%" echo ===== %%S  exit code !ERRORLEVEL!  end !TIME!
)
>> "%LOG%" echo.
>> "%LOG%" echo ===== task1_finite_bulk.py --precision 55
"%PY%" -B task1_finite_bulk.py --precision 55 >> "%LOG%" 2>&1
>> "%LOG%" echo ----- exit code !ERRORLEVEL!
>> "%LOG%" echo ===== task1_finite_bulk.py --test 2.1e27 0
"%PY%" -B task1_finite_bulk.py --test 2.1e27 0 >> "%LOG%" 2>&1
>> "%LOG%" echo ----- exit code !ERRORLEVEL!
>> "%LOG%" echo ===== task1_finite_bulk.py --test 2.1e27 -2e27
"%PY%" -B task1_finite_bulk.py --test 2.1e27 -2e27 >> "%LOG%" 2>&1
>> "%LOG%" echo ----- exit code !ERRORLEVEL!
>> "%LOG%" echo ===== run finished %DATE% %TIME%
popd
echo Done. Log written to %LOG%
endlocal
