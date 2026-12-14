"""Native phase/rigid-wall checks without private geometry or CFD integration."""
from pathlib import Path
import argparse,json,math,os,shutil,subprocess
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--build',type=Path,required=True);p.add_argument('--compiler',default='gfortran');a=p.parse_args()
build=a.build.resolve();test=build/'motion_checks';test.mkdir(exist_ok=False)
compiler=shutil.which(a.compiler) or a.compiler
env=os.environ.copy();env['PATH']=str(Path(compiler).parent)+os.pathsep+env.get('PATH','');env['OMP_NUM_THREADS']='1'
receipt=json.loads((build/'build_receipt.json').read_text())
for name in ['rotor.in','rotation_scale.in','tip_seal.in','motion_transition.in','motion_transition_next.in','motion_transition_third.in']:shutil.copy2(ROOT/'setup'/name,test/name)
shutil.copy2(ROOT/'tests/motion_probe.f90',test/'motion_probe.f90')
exe=test/('motion_probe.exe' if os.name=='nt' else 'motion_probe')
objs=['mod_common','mod_flowarray','mod_stl_sdf','mod_rotor_motion','mod_ibm_surface_velocity']
subprocess.run([compiler,*receipt['flags'],'-I',str(build),str(test/'motion_probe.f90'),*[str(build/(n+'.o')) for n in objs],'-o',str(exe)],cwd=test,env=env,check=True)
profiles=json.loads((ROOT/'setup/previous_motion_profiles.json').read_text())+[json.loads((ROOT/'setup/motion_profile.json').read_text())]
times=sorted(set([i*1.0/2000 for i in range(2001)]+[p[k]+eps for p in profiles for k in ['start_s','ramp_end_s'] for eps in [-1e-9,0,1e-9]]))
(test/'times.txt').write_text(str(len(times))+'\n'+'\n'.join(map(repr,times))+'\n')
def expected(t):
    om=-2000*math.pi/30;v=min(max(t,0),.12)
    angle=om*.5*(v-.12/math.pi*math.sin(math.pi*v/.12))+om*max(t-.12,0)
    omega=om*.5*(1-math.cos(math.pi*v/.12))
    for q in profiles:
        if t<q['start_s']:continue
        v=min(t-q['start_s'],q['duration_s']);d=q['duration_s'];w0=q['initial_signed_rpm']*math.pi/30;w1=q['target_signed_rpm']*math.pi/30
        angle=q['initial_angle_rad']+w0*v+(w1-w0)*.5*(v-d/math.pi*math.sin(math.pi*v/d))+w1*max(t-q['ramp_end_s'],0)
        omega=w0+(w1-w0)*.5*(1-math.cos(math.pi*v/d))
    return angle,omega
r=subprocess.run([str(exe)],cwd=test,env=env,capture_output=True,text=True);assert r.returncode==0,r.stderr
samples=[list(map(float,line.split()[1:])) for line in r.stdout.splitlines() if line.startswith('SAMPLE')]
assert len(samples)==len(times)
phase=omega_error=wall=0
for t,angle,omega,vy,vz,fy,fz in samples:
    aa,ww=expected(t);phase=max(phase,abs(angle-aa));omega_error=max(omega_error,abs(omega-ww));wall=max(wall,abs(vy+ww*.008),abs(vz-ww*.006));assert fy==fz==0
assert phase<2e-10 and omega_error<2e-9 and wall<2e-11
bad=[]
for name,invalid in [
    ('motion_transition_next.in',[(0,.1),(1,100),(2,-9999),(3,30000),(4,0)]),
    ('motion_transition_third.in',[(0,.6),(1,100),(2,-29999),(3,90000),(4,0)])]:
    original=(test/name).read_text()
    for column,value in invalid:
        tokens=original.split();tokens[column]=str(value);(test/name).write_text(' '.join(tokens)+'\n')
        r=subprocess.run([str(exe)],cwd=test,env=env,capture_output=True,text=True)
        assert r.returncode!=0,(name,column);bad.append([name,column])
    (test/name).write_text(original)
result={'status':'PASS','samples':len(samples),'phase_error_rad':phase,'omega_error_rad_s':omega_error,'wall_error_m_s':wall,'fixed_wall_zero':True,'invalid_input_checks':len(bad),'CFD_launched':False,'private_geometry_used':False}
(test/'result.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
