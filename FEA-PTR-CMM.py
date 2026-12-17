from pathlib import Path
import argparse,json,unittest
from fea.experiments import run,write_json
from fea.certify import replay_ledger,replay_screening,verify_pair,replay_evidence,System,Poly

def run_tests():
    suite=unittest.defaultTestLoader.discover(str(Path(__file__).parent/'tests'))
    r=unittest.TextTestRunner(verbosity=2).run(suite)
    if not r.wasSuccessful():raise SystemExit(1)
    return r.testsRun

def replay(path):
    data=json.loads(Path(path).read_text());
    if 'input_probes' in data:
        from fea.history import replay_bound
        ok=replay_bound(data)
    elif 'accepted_H1' in data:ok=replay_screening(data)
    elif 'certificate' in data:
        s=System.load(data['system']);i,j=s.byname[data['source']],s.byname[data['representative']];z=data['certificate'];status=z['status'];C=Poly.load(z['guard']) if status in ('D','T') else None;r=verify_pair(s,i,j,z['H'],[C] if status=='D' else [],[C] if status=='T' else []);ok=r['status']==status and replay_evidence(s,i,j,z,r)
    else:ok=replay_ledger(data)
    print('LEDGER VERIFIED' if ok else 'LEDGER FAILED');return 0 if ok else 1

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path(__file__).parent/'results')
    p.add_argument('--skip-figures',action='store_true')
    p.add_argument('--skip-tests',action='store_true')
    p.add_argument('--tests-only',action='store_true')
    p.add_argument('--verify-ledger',type=Path)
    args=p.parse_args(argv)
    if args.verify_ledger:return replay(args.verify_ledger)
    n=run_tests() if not args.skip_tests or args.tests_only else 0
    if args.tests_only:return 0
    report=run(args.output)
    if not args.skip_figures:
        from fea.plots import plot_all
        plot_all(report,args.output)
    write_json(args.output/'evidence'/'execution.json',{'tests_passed':n,'figures_skipped':args.skip_figures,'status':'COMPLETED'})
    print(f'Completed: {args.output.resolve()}');return 0
if __name__=='__main__':raise SystemExit(main())
