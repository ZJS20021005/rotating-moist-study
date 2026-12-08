"""Compile and exercise the actual optional bou.in namelist parser block."""
from pathlib import Path
import hashlib
import json
import subprocess
import tempfile
import sys

source=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'source'
source=source.resolve()
result_path=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('parser_results.json')
papero=(source/'papero.f90').read_text()
declarations=papero[papero.index('      use, intrinsic'):papero.index('      call MPI_INIT')]
block=papero[papero.index('      ! Optional namelist in bou.in;'):papero.index('      if(ubcbot.ne.0')]
program='program parser_test\n'+declarations+"\n      myid=0\n      Sm=.7d0\n"+block+"\n      write(*,*) 'TEST_RESULT',qvap_bottom_bc,qfluxbot\nend program\nsubroutine MPI_ABORT(comm,code,ierr)\n integer :: comm,code,ierr\n print *, 'TEST_ABORT',code\n stop 99\nend subroutine\n"
legacy='! existing rows, retained by main positional reader\n!---------- Diagnostic output intervals --------------!\nTSTAT_DIAG TSCALE_DIAG TFORCE_DIAG\n0.1d0 1d0 5d0\n'
fixtures=[
 ('legacy_no_block',legacy,True,0,0),
 ('positive',legacy+'&moisture_boundary qvap_bottom_bc=1, qfluxbot=.02d0 /\n',True,1,.02),
 ('zero',legacy+'&moisture_boundary qvap_bottom_bc=1, qfluxbot=0d0 /\n',True,1,0),
 ('negative',legacy+'&moisture_boundary qvap_bottom_bc=1, qfluxbot=-.02d0 /\n',True,1,-.02),
 ('explicit_legacy',legacy+'&moisture_boundary qvap_bottom_bc=0 /\n',True,0,0),
 ('mode0_ignores_flux',legacy+'&moisture_boundary qvap_bottom_bc=0, qfluxbot=1d0 /\n',True,0,0),
 ('uppercase',legacy+'&MOISTURE_BOUNDARY QVAP_BOTTOM_BC=1,QFLUXBOT=.03D0 /\n',True,1,.03),
 ('mixed_case',legacy+'&MoIsTuRe_BoUnDaRy Qvap_Bottom_Bc=1,Qfluxbot=.04d0 /\n',True,1,.04),
 ('multiline',legacy+'&moisture_boundary\n qvap_bottom_bc=1, ! comment\n qfluxbot=.01d0\n/\n',True,1,.01),
 ('trailing_comments',legacy+'&moisture_boundary qvap_bottom_bc=1,qfluxbot=.02d0 / ! end\n! trailing\n',True,1,.02),
 ('missing_flux',legacy+'&moisture_boundary qvap_bottom_bc=1 /\n',False,None,None),
 ('invalid_mode',legacy+'&moisture_boundary qvap_bottom_bc=2,qfluxbot=.02d0 /\n',False,None,None),
 ('bad_value',legacy+'&moisture_boundary qvap_bottom_bc=1,qfluxbot=bad /\n',False,None,None),
 ('unterminated',legacy+'&moisture_boundary qvap_bottom_bc=1,qfluxbot=.02d0\n',False,None,None),
 ('duplicate',legacy+'&moisture_boundary qvap_bottom_bc=1,qfluxbot=.02d0 /\n&moisture_boundary qvap_bottom_bc=1,qfluxbot=.03d0 /\n',False,None,None),
 ('unknown_variable',legacy+'&moisture_boundary qvap_bottom_bc=1,qfluxbot=.02d0,unknown=1 /\n',False,None,None),
]
results=[]
with tempfile.TemporaryDirectory() as tmp:
 work=Path(tmp)
 (work/'parser_test.f90').write_text(program)
 flags=['gfortran','-fdefault-real-8','-fdefault-double-8','-ffree-line-length-none','-fcheck=all','-I/usr/mpi/gcc/openmpi-4.1.7a1/include']
 subprocess.run(flags+['-c',str(source/'param.f90'),'-o','param.o'],cwd=work,check=True,capture_output=True)
 subprocess.run(flags+['-c',str(source/'papero.f90'),'-o','papero.o'],cwd=work,check=True,capture_output=True)
 subprocess.run(flags+['parser_test.f90','param.o','-o','parser_test'],cwd=work,check=True,capture_output=True)
 for name,text,valid,mode,flux in fixtures:
  (work/'bou.in').write_text(text)
  run=subprocess.run([str(work/'parser_test')],cwd=work,text=True,capture_output=True)
  if valid:
   values=next((line.split()[1:] for line in run.stdout.splitlines() if 'TEST_RESULT' in line),None)
   passed=run.returncode==0 and values is not None and int(values[0])==mode and abs(float(values[1])-flux)<1e-14
  else: passed=run.returncode!=0 and 'TEST_ABORT' in run.stdout
  results.append({'name':name,'expected_accept':valid,'passed':passed,'returncode':run.returncode})
summary={'cases':len(results),'all_pass':all(r['passed'] for r in results),'actual_param_compiled':True,'actual_papero_compiled':True,'method':'Actual source declarations and optional parser block extracted verbatim; MPI_ABORT is test stub; all other input parsing and DNS stepping excluded.','papero_sha256':hashlib.sha256((source/'papero.f90').read_bytes()).hexdigest(),'fixtures':results}
result_path.write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
if not summary['all_pass']: raise SystemExit(1)
