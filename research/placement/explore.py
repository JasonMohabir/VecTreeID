"""Build an offline placement explorer from EPA-ng jplace and decision rows."""

import argparse
import csv
import json
import math
import re
from pathlib import Path

# Only publish columns needed by the viewer. Jplace metadata may contain file paths.
KEEP = "query placement_id decision candidate genus reported reason observed d1 gap support total genus_support synthesis_score p_candidate p_genus p_missing".split()
TOKEN = re.compile(
    r"""\s*('(?:[^']|'')*'|\[[^\]]*\]|\{\d+\}|[(),:;]|[^\s\[\](){}:,;]+)"""
)


def parse_tree(source):
    """Numbered Newick with EPA {edge} suffixes. Flat rows avoid depth limits."""
    nodes, edges, stack = [], {}, []
    current, need_child, length, ended = -1, True, False, False
    pos = 0
    source = source.strip()
    while pos < len(source):
        m = TOKEN.match(source, pos)
        if not m:
            raise ValueError("Invalid Newick token at offset %d" % pos)
        token = m[1]
        pos = m.end()
        if token.startswith("["):
            continue
        if ended:
            raise ValueError("Trailing Newick content")
        if need_child:
            if token in (",", ")", ":", ";") or token.startswith("{"):
                raise ValueError("Expected a Newick child")
            parent = stack[-1] if stack else -1
            current = len(nodes)
            # parent, edge number, label, descendant tips, child indexes
            nodes.append([parent, None, "", 0, []])
            if parent >= 0:
                nodes[parent][4].append(current)
            if token == "(":
                stack.append(current)
                continue
            need_child = False
        n = nodes[current]
        if length:
            if not math.isfinite(float(token)):
                raise ValueError("Nonfinite branch length")
            length = False
        elif token == ":":
            length = True
        elif token.startswith("{"):
            edge = int(token[1:-1])
            if edge in edges or n[1] is not None:
                raise ValueError("Duplicate edge number")
            n[1] = edge
            edges[edge] = current
        elif token == ",":
            if not stack:
                raise ValueError("Unexpected comma")
            need_child = True
        elif token == ")":
            if not stack:
                raise ValueError("Unbalanced tree")
            current = stack.pop()
        elif token == ";":
            ended = True
        elif token == "(" or n[2]:
            raise ValueError("Unexpected Newick label")
        else:
            n[2] = token[1:-1].replace("''", "'") if token.startswith("'") else token
    if not ended or stack or need_child or length:
        raise ValueError("Incomplete Newick tree")
    for node in reversed(nodes):
        if not node[4]:
            if not node[2]:
                raise ValueError("Missing tip name")
            node[3] = 1
        else:
            node[3] = sum(nodes[k][3] for k in node[4])
    return nodes, edges


def build(jplace, decisions):
    tree, index = parse_tree(jplace["tree"])
    fields = jplace["fields"]
    edge_col, weight_col = fields.index("edge_num"), fields.index("like_weight_ratio")
    groups, lookup = [], {}
    for placement in jplace["placements"]:
        hits = []
        for p in placement["p"]:
            if len(p) != len(fields):
                raise ValueError("Malformed placement row")
            e, w = p[edge_col], float(p[weight_col])
            if e not in index or not 0 <= w <= 1:
                raise ValueError("Unknown placement edge or invalid weight")
            hits.append([index[e], w])
        hits.sort(key=lambda hit: (-hit[1], hit[0]))
        total = math.fsum(w for k, w in hits)
        if total > 1.0001:
            raise ValueError("Retained likelihood weight exceeds 1")
        names = placement.get("n") or [p[0] for p in placement.get("nm", [])]
        if not names:
            raise ValueError("Placement group without names")
        for name in names:
            if name in lookup:
                raise ValueError("Duplicate placement ID")
            lookup[name] = len(groups)
        groups.append(dict(hits=hits, total=total))
    rows, seen = [], set()
    for raw in decisions:
        r = {key: raw.get(key) or "" for key in KEEP}
        name = r["query"]
        if not name or name in seen:
            raise ValueError("Expected unique, nonempty query IDs")
        seen.add(name)
        # place.py coalesces identical observations under a hashed representative.
        key = r["placement_id"] or name
        r["group"] = lookup.get(key)
        if r["group"] is not None and r["total"]:
            r["mismatch"] = not math.isclose(
                float(r["total"]), groups[r["group"]]["total"], abs_tol=1e-5
            )
        rows.append(r)
    if not rows:
        raise ValueError("The decision file has no rows")
    return dict(tree=tree, groups=groups, rows=rows)


def render(data):
    # Script data must not contain closing tags, even within quoted identifiers.
    payload = json.dumps(
        data, ensure_ascii=True, allow_nan=False, separators=(",", ":")
    )
    payload = (
        payload.replace("&", r"\u0026").replace("<", r"\u003c").replace(">", r"\u003e")
    )
    return PAGE.replace("__DATA__", payload)


PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>VecTreeID · Placement explorer</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#192e37;background:#f5f6f3;font:15px/1.5 system-ui,sans-serif}
header{background:#15323a;color:white;padding:16px max(4vw,18px);display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap}
header b{letter-spacing:.04em;color:#97e0c8;margin-right:15px}header span{font-size:13px;color:#d1e2df}
main{display:grid;grid-template-columns:minmax(230px,25%) minmax(0,1fr);max-width:1460px;margin:auto}
aside,article{padding:26px clamp(14px,2.4vw,38px);min-width:0}aside{background:white;border-right:1px solid #d9e2e1;position:sticky;top:0;height:100vh;display:flex;flex-direction:column}
button,input,select{font:inherit;color:inherit;background:white;border:1px solid #becfca;border-radius:6px;padding:8px 11px}
button{cursor:pointer;text-align:left}button:hover,button[aria-pressed=true]{background:#e0f3ec;color:#065444;border-color:#2a8878}
:focus-visible{outline:3px solid #ce8436;outline-offset:1px}input,select{margin-bottom:10px;width:100%}
h1,h2,h3,p{margin:0 0 12px}h1{font:600 clamp(24px,3vw,38px)/1.15 Georgia,serif}h2{font-size:18px}h3{font-size:15px}
small,.muted{color:#516671;font-size:13px}.tag{font-weight:650;font-size:12px;letter-spacing:.09em;text-transform:uppercase;color:#206856}
#queries{overflow-y:auto;min-height:0;padding:3px;margin:8px -3px}#queries button{border:1px solid transparent;border-bottom-color:#e1e7e5;width:100%;display:block;padding:10px}
#queries [aria-pressed=true]{border-color:#278876}#queries span{display:block;font-size:13px}
article,button{overflow-wrap:anywhere}section{padding:19px 21px;background:white;border:1px solid #dce4e0;border-radius:10px;margin:16px 0}
.metrics{display:grid;grid-template-columns:repeat(auto-fit,minmax(110px,1fr));gap:14px;margin:18px 0 0;font-variant-numeric:tabular-nums}
.metrics strong{display:block;font-size:21px}.split{display:grid;grid-template-columns:minmax(190px,42%) 1fr;gap:24px}
#weights{max-height:470px;overflow-y:auto;padding:2px}#weights button{margin-bottom:4px;width:100%;padding:7px 10px;border-color:#dce5e3;font-variant-numeric:tabular-nums}
#weights b{float:right}i.bar{display:block;height:5px;border-radius:5px;background:#dae8e5;margin-top:6px;overflow:hidden}i.bar i{display:block;background:#188476;height:100%}
#path{display:flex;flex-wrap:wrap;gap:4px;max-height:185px;overflow:auto;padding:3px;margin-bottom:14px}
#path button{font-size:13px;padding:3px 7px}#inspector{min-width:0}ul{padding-left:18px;margin:0 0 14px}
li{margin:6px 0}li small{display:block}details{margin:14px 0}summary{cursor:pointer;font-weight:600}.warn{background:#fff1ce;padding:10px;color:#714807;border-radius:4px}
@media(max-width:820px){main,.split{display:block}aside{position:static;height:auto;padding-bottom:12px}#queries{max-height:175px}#weights{max-height:230px;margin-bottom:20px}section{padding:15px}}
</style></head><body>
<header><div><b>VecTreeID</b>Placement explorer</div><span id="summary"></span></header>
<main><aside><h2>Queries</h2><input type="search" id="search" aria-label="Search queries" placeholder="Find a query or taxon">
<select id="filter" aria-label="Filter by decision"><option value="">All decisions</option></select>
<small id="count" role="status"></small><nav id="queries" aria-label="Query results"></nav></aside>
<article id="article"></article></main>
<script id="payload" type="application/json">__DATA__</script>
<script>
'use strict';
const $=id=>document.getElementById(id), {rows,groups,tree}=JSON.parse($('payload').textContent);
function add(parent,tag,text='',cls=''){
 const e=document.createElement(tag);e.textContent=text;if(cls)e.className=cls;parent.append(e);return e;
}
function button(parent,text,selected,action){
 const e=add(parent,'button',text);e.setAttribute('aria-pressed',selected);e.onclick=action;return e;
}
function pct(n){
 if(n===''||n==null||!Number.isFinite(+n))return '—';
 const v=100*Number(n);
 return (v>0&&v<.01?'<0.01':v>99.99&&v<100?'>99.99':v.toFixed(2))+'%';
}
const plain=s=>s.replaceAll('_',' '), article=$('article');
const matched=rows.filter(r=>r.group!=null).length;
$('summary').textContent=matched+' of '+rows.length+' queries linked · '+tree[0][3].toLocaleString()+' reference tips';
for(const status of [...new Set(rows.map(r=>r.decision))].sort()){
 if(status)add($('filter'),'option',plain(status)).value=status;
}
let active=rows.find(r=>r.group!=null)||rows[0], visible=rows;
function filter(){
 const needle=$('search').value.trim().toLowerCase(), d=$('filter').value;
 visible=rows.filter(r=>(!d||r.decision===d)&&[r.query,r.candidate,r.genus,r.reported,r.reason,r.placement_id].join(' ').toLowerCase().includes(needle));
 if(!visible.includes(active))active=visible[0];
 $('queries').replaceChildren();$('count').textContent=visible.length+' matching queries';
 for(const r of visible){
  const e=button($('queries'),'',active===r,()=>{
   const old=$('queries').querySelector('[aria-pressed=true]');if(old)old.setAttribute('aria-pressed',false);
   active=r;e.setAttribute('aria-pressed',true);draw();
  });
  add(e,'b',r.query);add(e,'span',[plain(r.decision),r.reported].filter(Boolean).join(' · '),'muted');
 }
 draw();
}
function tips(parent,roots,title){
 const n=roots.reduce((v,i)=>v+tree[i][3],0);if(!n)return;
 add(parent,'h3',title+' · '+n);const ul=add(parent,'ul');
 let shown=0;const stack=roots.slice().reverse();
 while(stack.length&&shown<5){
  const i=stack.pop(),node=tree[i];
  if(node[4].length){for(let k=node[4].length-1;k>=0;k--)stack.push(node[4][k]);continue;}
  const parts=node[2].split('|'), li=add(ul,'li',parts.length>=3?parts.slice(2).join('|').replaceAll('-',' '):node[2]);
  if(parts.length>=3)add(li,'small',parts[0]+' · taxon '+parts[1]);shown++;
 }
 if(n>shown)add(ul,'li','Showing '+shown+' of '+n+' in tree order','muted');
}
function inspect(target,leaf,current){
 target.replaceChildren();const route=[];
 for(let i=leaf;i>=0;i=tree[i][0])route.push(i);
 add(target,'h3','Path from the root');
 const path=add(target,'div');path.id='path';
 for(const i of route.reverse()){
  const b=button(path,i===0?'Root':tree[i][1]!=null?'#'+tree[i][1]:'Node '+i,current===i,()=>inspect(target,leaf,i));
  b.title=tree[i][3]+' descendant tips';
 }
 const selected=path.querySelector('[aria-pressed=true]');
 path.scrollTop=Math.max(0,selected.offsetTop-path.offsetTop-path.clientHeight+selected.offsetHeight+4);
 const parent=tree[current][0];
 tips(target,[current],'Below this node');
 if(parent>=0)tips(target,tree[parent][4].filter(i=>i!==current),'Sibling branches');
}
function draw(){
 const r=active;article.replaceChildren();
 if(!r){add(article,'h2','No matching queries');add(article,'p','Clear the search or change the decision filter.');return;}
 add(article,'p','Query · '+r.query,'tag');add(article,'h1',r.reported||'No taxon reported');
 add(article,'p',[plain(r.decision),plain(r.reason)].filter(Boolean).join('  /  '),'muted');
 const info=add(article,'section');
 add(info,'h2','Decision evidence');
 add(info,'p','Nearest species candidate · '+(r.candidate||'Unresolved'));
 const grid=add(info,'div','','metrics');
 for(const [key,val] of [['Observed bases',r.observed],['Mismatches',r.d1],['Species gap',r.gap],['Species support',r.candidate?pct(r.support):'—'],['Genus support',pct(r.genus_support)]]){
  const field=add(grid,'div');add(field,'small',key);add(field,'strong',val||'—');
 }
 if(r.synthesis_score){
  add(info,'p','Synthesis score · '+Number(r.synthesis_score).toFixed(3)+' · species cutoff 0.843 for the archived model','muted');
 }
 if(r.p_missing){
  add(info,'p','Open model estimates · candidate correct '+pct(r.p_candidate)+' · genus correct '+pct(r.p_genus)+' · species absent '+pct(r.p_missing),'muted');
  add(info,'p','These estimates depend on the assumed prevalence of missing species. The events can overlap. The open model is experimental and separate from the synthesis score.','muted');
 }
 const detail=add(info,'details');add(detail,'summary','How to read the evidence');
 add(detail,'p','Mismatches count differences from the closest reference over observed bases. The gap measures extra differences to a competing species. Ties can leave the candidate unresolved.');
 add(detail,'p','Species support sums placement weights where the unique nearest species by tree distance at the insertion point agrees with the candidate. Genus support uses its genus. These values come from the decision table.');
 const block=add(article,'section'),group=groups[r.group];
 add(block,'h2','Retained placements');
 if(!group||!group.hits.length){
  add(block,'p',r.placement_id||r.total?'No matching placement evidence was found for this decision.':'No placement was recorded for this query.','warn');return;
 }
 add(block,'p',group.hits.length+' edges · '+pct(group.total)+' of total weight · '+(r.placement_id||r.query),'muted');
 if(r.mismatch)add(block,'p','The retained weight differs from the decision table. Check that the two files are from the same run.','warn');
 add(block,'p','Each weight compares branches under the fitted tree and model. It is not a probability of species identity. Filtering may remove branches. The bars use the original weights.');
 add(block,'p','Choose a branch, then select any node on its path. Tips show tree order, not nearest distances or votes.','muted');
 const split=add(block,'div','','split'), list=add(split,'div'), view=add(split,'div');
 list.id='weights';view.id='inspector';
 for(const [rank,[i,w]] of group.hits.entries()){
  const item=button(list,'',rank===0,()=>{
   list.querySelector('[aria-pressed=true]').setAttribute('aria-pressed',false);item.setAttribute('aria-pressed',true);inspect(view,i,i);
  });
  add(item,'b',pct(w));add(item,'span','Edge '+tree[i][1]);item.title='Likelihood weight ratio '+w;
  add(add(item,'i','','bar'),'i').style.width=(100*w)+'%';
 }
 inspect(view,group.hits[0][0],group.hits[0][0]);
}
$('search').oninput=filter;$('filter').onchange=filter;filter();
</script></body></html>"""


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jplace", type=Path, required=True)
    p.add_argument("--decisions", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.resolve() in {args.jplace.resolve(), args.decisions.resolve()}:
        p.error("Output must differ from both input paths")
    jplace = json.loads(args.jplace.read_text(encoding="utf-8-sig"))
    with args.decisions.open(encoding="utf-8-sig", newline="") as stream:
        data = build(jplace, csv.DictReader(stream, delimiter="\t"))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render(data), encoding="utf-8")
    print(
        f"{len(data['rows'])} decisions, {sum(r['group'] is not None for r in data['rows'])} linked to placements"
    )


if __name__ == "__main__":
    main()
