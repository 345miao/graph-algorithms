import sys, re, subprocess, os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parent))
import lab
from tests.cli_checks import check_oj
ROOT=lab.ROOT; OUT=ROOT/"oj_submissions"
OUT.mkdir(exist_ok=True)
# Project-specific source trimmer: operates on oj_all.cpp, not a general C++ parser.
# Recognize current unindented namespace-scope definitions, keeping classes whole.
start=re.compile(r'(?m)^(?:(?:template[^\n]*\n)*inline\b|(?:struct|class|enum|using|constexpr)\b)')
word=re.compile(r'\b[A-Za-z_]\w*\b')
lex=re.compile(r'//[^\n]*|/\*[\s\S]*?\*/|"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'')
def names(code):return set(word.findall(lex.sub(' ',code)))
def decl_name(code):
 s=re.sub(r'^template[^\n]*\n','',code).strip()
 m=re.match(r'(?:struct|class|enum(?:\s+class)?|using)\s+(\w+)',s)
 if m:return m[1]
 if s.startswith('constexpr '):return re.search(r'\b(\w+)\s*=',s).group(1)
 if s.startswith('inline '):return re.search(r'\b(\w+)\s*\(',s).group(1)
 raise ValueError(s[:90])
def specialize(source,problem):
 active=True; stack=[]; result=[]
 for line in source.splitlines():
  m=re.match(r'^#(if|elif) GTA_OJ (.*)$',line)
  if m:
   hits={int(s) for s in re.findall(r'(?:==\s*)(\d+)',m[2])}; assert hits
   if m[1]=='if':stack.append([active,False]);
   outer,matched=stack[-1];active=outer and not matched and problem in hits;stack[-1][1]=matched or problem in hits
  elif line=='#else':
   outer,matched=stack[-1];active=outer and not matched;stack[-1][1]=True
  elif line=='#endif':active=stack.pop()[0]
  elif line.startswith('#error'):
   if active:raise ValueError('No selected entry')
  elif active:result.append(line)
 assert not stack
 return '\n'.join(result)
def build(target):
 p=lab.TARGETS[target]; src=(ROOT/'oj_all.cpp').read_text(encoding='utf-8'); decls=[]
 sections=list(re.finditer(r'(?ms)^namespace gta \{\n(.*?)^\} // namespace gta\s*$',src)); assert len(sections)==8, len(sections)
 for section in sections:
  body=section[1]; positions=[m.start() for m in start.finditer(body)]
  for a,b in zip(positions,positions[1:]+[len(body)]):
   code=body[a:b].strip();decls.append((decl_name(code),code))
 adapter_start=src.index('\n#if GTA_OJ == 1003\n')
 adapter=specialize(src[adapter_start+1:],p)
 adapter=re.sub(r'(?m)^#include .*\n','',adapter).strip()
 # Remove unused adapter helpers, keeping whole main or GraphAlgorithms class.
 if p!=1003:
  for f in ('graph_case','bipartite_case'):
   a=re.search(r'(?m)^Graph '+f+r'\([^\n]*\) \{',adapter)
   if not a:continue
   b=adapter.index('\n}',a.end())+2
   other=adapter[:a.start()]+adapter[b:]
   if f not in names(other):adapter=other
 # Dependency closure over token identities. False positives retain definitions.
 needed=names(adapter); found=set(); changes=True
 while changes:
  changes=False
  for n,code in decls:
   if n in needed and n not in found:found.add(n);needed|=names(code);changes=True
 hdr='\n'.join(dict.fromkeys(re.findall(r'(?m)^#include <[^>]+>',src)))
 code=f'#define GTA_OJ {p}\n{hdr}\n\nnamespace gta {{\n'+ '\n\n'.join(c for n,c in decls if n in found)+'\n} // namespace gta\n\n'+adapter+'\n'
 platform, problem_label=lab.selector(target)
 path=OUT/(platform+'_'+problem_label+'.cpp');path.write_text(code,encoding='utf-8',newline='\n')
 return target,path,len(code.encode()),len(found)
def verify(row):
 target,path,n,nd=row; verification=ROOT/'build'/'trim-verify';verification.mkdir(parents=True,exist_ok=True)
 app=verification/(path.stem+lab.SUFFIX); cpp=path
 if target=='P1003':
  cpp=verification/'HYDRO_P1003_test.cpp';h=(ROOT/'tests/p1003.cpp').read_text();cpp.write_text('#include "'+Path(os.path.relpath(path,verification)).as_posix()+'"\n'+h.split('#endif',1)[1],encoding='utf-8')
 result=subprocess.run([lab.compiler(),'-std=c++17','-O2',str(cpp.relative_to(ROOT)),'-o',str(app.relative_to(ROOT))],cwd=ROOT,stderr=subprocess.PIPE,text=True)
 if result.returncode: return f'{target} FAIL {result.stderr[:1000]}'
 try:check_oj(target,app)
 except Exception as e:return f'{target} SAMPLE_FAIL {e}'
 return f'{target} PASS {n} bytes {nd} declarations'
if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser(description='Trim graph lab oj_all.cpp to self-contained submissions (Python 3.12)')
 parser.add_argument('oj',nargs='?');parser.add_argument('problem',nargs='?');parser.add_argument('--verify',action='store_true',help='Compile and run local adapter tests')
 parser.add_argument('--list',action='store_true',help='List supported OJ/problem pairs')
 args=parser.parse_args()
 if args.list:
  for t in lab.TARGETS: print(*lab.selector(t))
  sys.exit(0)
 if args.oj is None and args.problem is None:
  rows=[build(t) for t in lab.TARGETS]
  if args.verify:
   with ThreadPoolExecutor(max_workers=4) as pool:
    results=list(pool.map(verify,rows))
   for res in results:print(res,flush=True)
   sys.exit(0 if all(' PASS ' in res for res in results) else 1)
  for t,path,n,nd in rows:print(f'{path.name}: {n} bytes; {nd} declarations')
 else:
  matches=[t for t in lab.TARGETS if lab.selector(t)==(args.oj.upper(),args.problem)] if args.oj and args.problem else []
  if len(matches)!=1:parser.error('Unknown OJ/problem pair; use HYDRO P1003, LUOGU P3376, LIBRARY_CHECKER scc or UVA 10296')
  row=build(matches[0]); print(f'{row[1]} ({row[2]} bytes; {row[3]} declarations)')
  if args.verify:
   result=verify(row);print(result);sys.exit(0 if ' PASS ' in result else 1)
