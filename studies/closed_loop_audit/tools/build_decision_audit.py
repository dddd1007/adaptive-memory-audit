"""Create an original decision-point diagram without numerical data."""
from pathlib import Path
import subprocess, argparse, os
parser=argparse.ArgumentParser();parser.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parent/'figures');D=parser.parse_args().output_dir;D.mkdir(parents=True,exist_ok=True)
parts=['<svg xmlns="http://www.w3.org/2000/svg" width="2400" height="1480" viewBox="0 0 1200 740"><rect width="1200" height="740" fill="white"/><defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10" fill="none" stroke="#444" stroke-width="1.5"/></marker></defs>']
def text(x,y,s,size=21,anchor='middle'):
 parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial,Helvetica,sans-serif" font-size="{size}" fill="#222">{s}</text>')
def sym(base,sub,sup=''):
 return base+f'<tspan baseline-shift="sub" font-size="18">{sub}</tspan>'+ (f'<tspan baseline-shift="super" font-size="18">{sup}</tspan>' if sup else '')
def box(x,y,label,notation,color='#23536c'):
 parts.append(f'<rect x="{x-110}" y="{y-45}" width="220" height="90" rx="6" fill="white" stroke="{color}" stroke-width="2.2"/>');text(x,y-7,label);text(x,y+28,notation)
def arrow(path,dash=False):
 ds='stroke-dasharray="9 7"' if dash else ''
 parts.append(f'<path d="{path}" fill="none" stroke="#444" stroke-width="2.3" {ds} marker-end="url(#arrow)"/>')
box(980,100,'Learner state',sym('X','t','L'))
box(720,100,'Context',sym('U','t'),'#666')
box(200,340,'System belief',sym('X','t','S'),'#805523')
box(460,340,'Planned action',sym('P','t'),'#805523')
box(720,340,'Enacted action',sym('E','t'),'#805523')
box(980,340,'Response',sym('Y','t+1'))
box(980,600,'Observation',sym('R','t'),'#666')
box(600,600,'Response record',sym('R','t')+', '+sym('Y','t+1','obs'))
box(200,600,'Updated history',sym('H','t+1'))
arrow('M310 340 H348');arrow('M570 340 H608');arrow('M830 340 H868')
arrow('M980 145 V293');arrow('M720 145 V293',True)
arrow('M762 145 L936 293',True)
arrow('M1090 100 H1155 V600 H1092',True)
text(1140,220,'Informative',20,anchor='end');text(1140,242,'observation',20,anchor='end')
arrow('M870 600 H712');arrow('M936 385 L684 553')
arrow('M490 600 H312');arrow('M200 555 V387')
text(245,480,'Next update',20,anchor='start')
text(600,708,'The recording gate retains the opportunity even when no response is observed.',20)
parts.append('</svg>');(D/'figure_decision_audit.svg').write_text('\n'.join(parts))
node=os.environ.get('NODE_BIN','node')
sharp=os.environ.get('SHARP_MODULE','sharp')
subprocess.run([node,'-e',"require(process.argv[1])(process.argv[2]).png().toFile(process.argv[3]).catch(e=>{console.error(e);process.exit(1)})",sharp,str(D/'figure_decision_audit.svg'),str(D/'figure_decision_audit.png')],check=True)
print('Created diagram SVG and PNG')
