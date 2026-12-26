"""Build a portable, offline point editor. Only the downloaded CSV is edited."""

import json
from math import ceil
from pathlib import Path

import numpy as np
from PIL import Image


def _frames(folder, i, row, vol):
    nz, ny, nx = vol["TPX2"].shape
    _, sy, sx = vol["voxel"]
    x, y, z = row["x_px"], row["y_px"], row["z_best"]
    # Keep the full observed interval and all endpoint slices, with context.
    zs = [z - 1, z + 1, row["z_first"], row["z_last"]]
    radius = 15.0
    for p in ("pole1", "pole2", "dna1", "dna2", "tangent1", "tangent2"):
        if p.startswith("tangent"):
            u, v, k = (row[f"tangent_x{p[-1]}"], row[f"tangent_y{p[-1]}"], row["tangent_z"])
        else:
            u, v, k = row[p + "_x"], row[p + "_y"], row[p + "_z"]
        if k is not None:
            zs.append(k)
            radius = max(radius, abs(u - x) * sx + 2, abs(v - y) * sy + 2)
    first, last = max(1, min(zs) - 2), min(nz, max(zs) + 2)
    rx, ry = ceil(radius / sx), ceil(radius / sy)
    left, top = max(0, round(x) - rx), max(0, round(y) - ry)
    right, bottom = min(nx, round(x) + rx + 1), min(ny, round(y) + ry + 1)
    w, h = right - left, bottom - top
    channels = []
    for name in ("TPX2", "DNA", "Actin"):
        a = vol[name][first - 1:last, top:bottom, left:right]
        lo, hi = np.percentile(a, [1, 99.8])
        if hi <= lo:
            hi = a.max()
        channels.append(np.clip((a - lo) * (255 / max(hi - lo, 1e-9)), 0, 255).astype("uint8"))
    for layer, (poles, dna, actin) in enumerate(zip(*channels), first):
        # A mosaic avoids canvas pixel reads, which browsers can block on file://.
        im = Image.new("RGB", (2 * w, 2 * h))
        planes = [Image.fromarray(a) for a in (poles, dna, actin)]
        for tile, position in zip(planes, [(0, 0), (w, 0), (0, h)]):
            im.paste(tile, position)
        im.paste(Image.merge("RGB", (planes[0], planes[2], planes[1])), (w, h))
        im.save(folder / f"{i}_{layer}.png", compress_level=2)
    return dict(left=left, top=top, w=w, h=h, first=first, last=last)


def write_review(out, rows, vol):
    """Write review.html beside frames/. Each row has the measurement schema."""
    out = Path(out)
    folder = out / "frames"
    folder.mkdir(parents=True, exist_ok=True)
    if not rows:
        (out / "review.html").write_text(
            '<!doctype html><meta charset="utf-8"><p>没有可复核的候选。请检查通道和检测设置。</p>',
            encoding="utf-8",
        )
        return
    clips = [_frames(folder, i, row, vol) for i, row in enumerate(rows, 1)]
    data = json.dumps(
        dict(rows=rows, clips=clips, sy=vol["voxel"][1], sx=vol["voxel"][2]),
        ensure_ascii=False, allow_nan=False, default=lambda x: x.item(),
    ).replace("<", r"\u003c")
    (out / "review.html").write_text(_PAGE.replace("__DATA__", data), encoding="utf-8")


_PAGE = r"""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>纺锤体逐层复核</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#ecf1f5;color:#1d3043;font:15px/1.5 system-ui,sans-serif}
header,main{max-width:1200px;margin:auto;padding:12px 18px}
header,nav,.bar{display:flex;gap:7px;align-items:center;flex-wrap:wrap}header{justify-content:space-between}
button,select,input,textarea{font:inherit;color:inherit;border:1px solid #b4c2d0;border-radius:6px;background:white;padding:5px 9px;max-width:100%}
button,select{cursor:pointer}button:hover:not(:disabled){border-color:#06a596}
button:disabled{opacity:.4;cursor:default}button.active,#save{background:#076f6a;color:white;border-color:#076f6a}
main{display:grid;grid-template-columns:minmax(0,1.45fr) minmax(400px,1fr);gap:14px;padding-top:0}
section,aside{background:white;border-radius:12px;padding:14px;min-width:0}
section{background:#102132;color:white;align-self:start}section button{background:#233c51;border-color:#476174}
section button.active{background:#64e0cd;color:#0c2730}#slider{padding:0;flex:1;min-width:75px}
.view{display:grid;place-items:center;background:#030a10;margin:12px 0;border-radius:8px;overflow:hidden}
canvas{display:block;max-width:100%;max-height:61vh;cursor:crosshair;touch-action:manipulation}
p{margin:8px 0}small,.sub{font-size:13px;color:#516576}section small{color:#b2c8d7}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:8px 10px}.grid select,.grid input,textarea{display:block;width:100%;min-width:0}
.grid label{min-width:0;font-size:14px}textarea{resize:vertical}aside .bar{margin-bottom:7px}
#keys>div{display:grid;grid-template-columns:1fr 1fr auto;gap:6px;margin:6px 0}
#keys button{font-size:13px;padding:5px;min-width:0}#keys span{display:block;font:12px/1.45 monospace;overflow-wrap:anywhere}
hr{border:0;border-top:1px solid #dde6eb;margin:12px 0}#notice{color:#8e4900}
@media(max-width:850px){main{display:block}aside{margin-top:12px}header,main{padding:10px}}
</style>
<header><strong>纺锤体逐层复核</strong>
<nav><button id="prev">← 上一个</button><select id="jump" aria-label="候选编号"></select>
<button id="next">下一个 →</button><span id="index"></span></nav>
<nav><span id="dirty" class="sub"></span><button id="save">下载 points_reviewed.csv</button></nav></header>
<main><section>
<nav id="channels"><button>TPX2</button><button>DNA</button><button>Actin</button><button>合成</button>
<label><input type="checkbox" id="lines" checked> 标线</label></nav>
<div class="view"><canvas id="image"></canvas></div>
<div class="bar"><button id="down">↓</button><strong id="ztext"></strong>
<input id="slider" type="range" aria-label="切换 Z 层"><button id="up">↑</button><button id="home">回主层</button></div>
<p id="pointer"></p><small>黄线为 TPX2，青线为 DNA，绿线为 Actin 切线。虚线或淡色圆圈表示其他层的投影。白十字为细胞中心。</small>
<p><small>合成图按红、绿、蓝显示 TPX2、Actin、DNA。各通道在当前候选的各层使用相同显示范围。只提供局部裁片和相邻层。</small></p>
</section>
<aside>
<div class="bar"><button id="browse">浏览 Esc</button><button id="center">7 中心</button><span id="xy"></span></div>
<div id="keys"></div>
<div class="bar"><button id="first">设首层</button><button id="best">设主层</button><button id="last">设末层</button><span id="bounds"></span></div>
<p class="sub">选端点后点图取坐标。取第 1 点后自动切换到第 2 点，可用 ↑ ↓ 换层。切线须在同层，换层重画请先清除。左右键切换候选。</p>
<p id="notice" role="status"></p><hr>
<div class="grid" id="fields"></div>
<label>备注<textarea rows="3" id="measure_note"></textarea></label>
<p class="sub">重复项请选择保留的编号。定稿会清空重复项和排除项的测量。自动角度在后期或末期优先用 DNA，其余用 TPX2。不可测时选 unmeasurable。</p>
<button id="reset">恢复当前候选原值</button>
<p class="sub">改动仅存于本页，刷新或关闭前请下载。下载后用 --points 导入 CSV 重新计算结果。</p>
</aside></main>
<script type="application/json" id="data">__DATA__</script>
<script>
"use strict";
const $ = id => document.getElementById(id);
const {rows, clips, sx, sy} = JSON.parse($("data").textContent);
const columns = Object.keys(rows[0]);
for (const r of rows) {
  for (const k of ["angle_source","radial_axis_source"])
    if (!r[k] || (r.reader === "automatic" && r[k] !== "DNA")) r[k] = "auto";
}
const originals = rows.map(r => ({...r}));
const axes = ["auto","TPX2","DNA","unmeasurable"];
const ratings = ["","low","medium","high","unmeasurable"];
const fields = [
  ["status","状态",["review","confirmed","excluded"]],
  ["mitotic_stage","分期",["uncertain","prometaphase-like","metaphase-like","anaphase-like","telophase-like","anaphase/early-telophase-like"]],
  ["angle_source","局部角度来源",axes], ["radial_axis_source","径向角度来源",axes],
  ["pole_confidence","极距可信度",ratings], ["angle_confidence","角度可信度",ratings],
  ["chromatin_confidence","染色质距离可信度",ratings],["confidence","总体可信度",ratings],
  ["duplicate_of","重复于",["",...rows.map(r => r.cell_id)]]
];
const groups = [
  ["TPX2","极", "#ffdc47", ["pole1_x","pole1_y","pole1_z"],["pole2_x","pole2_y","pole2_z"]],
  ["DNA","中心","#47e6ff", ["dna1_x","dna1_y","dna1_z"],["dna2_x","dna2_y","dna2_z"]],
  ["Actin","切线","#68ff88", ["tangent_x1","tangent_y1","tangent_z"],["tangent_x2","tangent_y2","tangent_z"]]
];
const canvas=$("image"), ctx=canvas.getContext("2d");
const tabs=[...$("channels").querySelectorAll("button")];
let i=0, z=1, channel=3, tool=0, bitmap=null, dirty=false;
const changedRows=new Set();
function change() {
  dirty=true;
  changedRows.add(i);
  $("dirty").textContent="尚未下载 · 已改 "+changedRows.size+" 个";
}
for (const [key,label,choices] of fields) {
  const box=document.createElement("label"), s=document.createElement("select");
  box.textContent=label;
  s.id=key;
  for (const v of choices) s.add(new Option(v || (key==="duplicate_of"?"无":"自动"),v));
  s.onchange=()=>{
    rows[i][key]=s.value || null;
    if (key==="duplicate_of" && s.value && rows[i].status==="confirmed")
      rows[i].status=$("status").value="review";
    change();
  };
  box.append(s);
  $("fields").append(box);
}
$("measure_note").oninput=e=>{rows[i].measure_note=e.target.value; change()};
rows.forEach((r,j)=>$("jump").add(new Option(r.cell_id,j)));
function choose(n) {
  tool=n;
  $("notice").textContent="";
  if (n>=1 && n<=6 && channel!==3) channel=Math.floor((n-1)/2);
  update();
}
const buttons=[$("browse")];
groups.forEach((g,j)=>{
  const bar=document.createElement("div");
  for (let p=0;p<2;p++) {
    const b=document.createElement("button"), n=j*2+p+1;
    b.append(n+" "+g[0]+" "+g[1]+(p+1), document.createElement("span"));
    b.onclick=()=>choose(n);
    buttons.push(b);
    bar.append(b);
  }
  const clear=document.createElement("button");
  clear.textContent="清除";
  clear.onclick=()=>{
    for (const k of [...g[3],...g[4]]) rows[i][k]=null;
    change(); choose(0);
  };
  bar.append(clear);
  $("keys").append(bar);
});
buttons.push($("center"));
$("center").onclick=()=>choose(7);
$("browse").onclick=()=>choose(0);
function draw() {
  const r=rows[i], c=clips[i], w=canvas.width, h=canvas.height;
  ctx.clearRect(0,0,w,h);
  if (!bitmap) return;
  ctx.drawImage(bitmap,(channel%2)*c.w,Math.floor(channel/2)*c.h,c.w,c.h,0,0,w,h);
  if (!$("lines").checked) return;
  const X=x=>(x-c.left+.5)*w/c.w, Y=y=>(y-c.top+.5)*h/c.h;
  function line(a,b,x,y) {
    ctx.beginPath(); ctx.moveTo(a,b); ctx.lineTo(x,y); ctx.stroke();
  }
  ctx.lineWidth=2.5;
  for (const g of groups) {
    const points=[g[3],g[4]].filter(k=>r[k[0]]!=null).map(k=>[X(r[k[0]]),Y(r[k[1]]),r[k[2]]]);
    ctx.strokeStyle=g[2];
    if (points.length===2) {
      if (points.some(p=>p[2]!==z)) ctx.setLineDash([8,6]);
      line(points[0][0],points[0][1],points[1][0],points[1][1]);
      ctx.setLineDash([]);
    }
    for (const [x,y,k] of points) {
      ctx.globalAlpha=k===z ? 1 : .45;
      ctx.beginPath(); ctx.arc(x,y,8,0,2*Math.PI); ctx.stroke();
    }
    ctx.globalAlpha=1;
  }
  const x=X(r.x_px), y=Y(r.y_px);
  ctx.strokeStyle="white";
  line(x-11,y,x+11,y); line(x,y-11,x,y+11);
}
function update() {
  const r=rows[i], c=clips[i];
  $("index").textContent=(i+1)+" / "+rows.length;
  $("prev").disabled=i===0; $("next").disabled=i===rows.length-1;
  $("up").disabled=z===c.last; $("down").disabled=z===c.first;
  $("slider").value=z;
  $("ztext").textContent="Z"+z+"  ("+c.first+"–"+c.last+")";
  $("bounds").textContent=r.z_first+"–"+r.z_last+"  主层 Z"+r.z_best;
  const coord=v=>Math.round(v*10)/10;
  $("xy").textContent="("+coord(r.x_px)+", "+coord(r.y_px)+")";
  $("pointer").textContent=tool ? "点图设置 "+buttons[tool].firstChild.textContent : "浏览模式 · 按 1–7 选点";
  buttons.forEach((b,j)=>b.classList.toggle("active",j===tool));
  tabs.forEach((b,j)=>b.classList.toggle("active",j===channel));
  groups.forEach((g,j)=>[g[3],g[4]].forEach(([x,y,k],p)=>{
    buttons[j*2+p+1].lastChild.textContent=r[x]==null ? "—" : coord(r[x])+","+coord(r[y])+" Z"+r[k];
  }));
  draw();
}
let request=0;
function layer(k) {
  const c=clips[i], id=++request;
  z=Math.min(c.last,Math.max(c.first,k));
  bitmap=null;
  update();
  const img=new Image();
  img.onload=()=>{ if (id===request) {bitmap=img;draw()} };
  img.onerror=()=>{ if (id===request) $("notice").textContent="无法打开图像，请检查同目录的 frames 文件夹。" };
  img.src="frames/"+(i+1)+"_"+z+".png";
}
function openRow(j) {
  i=Math.max(0,Math.min(rows.length-1,j));
  const c=clips[i], r=rows[i], scale=900/Math.max(c.w*sx,c.h*sy);
  canvas.width=Math.max(1,Math.round(c.w*sx*scale));
  canvas.height=Math.max(1,Math.round(c.h*sy*scale));
  $("slider").min=c.first; $("slider").max=c.last;
  $("jump").value=i;
  $("notice").textContent="";
  $("measure_note").value=r.measure_note || "";
  for (const [key] of fields) {
    const s=$(key), value=r[key] ?? "";
    if (![...s.options].some(o=>o.value===value)) s.add(new Option(value,value));
    s.value=value;
    if (key==="duplicate_of") for (const o of s.options) o.disabled=o.value===r.cell_id;
  }
  tool=0; layer(r.z_best);
}
canvas.onclick=e=>{
  if (!tool || !bitmap) return;
  const c=clips[i], r=rows[i], box=canvas.getBoundingClientRect();
  const x=c.left+Math.min(c.w-1,Math.floor((e.clientX-box.left)*c.w/box.width));
  const y=c.top+Math.min(c.h-1,Math.floor((e.clientY-box.top)*c.h/box.height));
  if (tool===7) {r.x_px=x;r.y_px=y}
  else {
    const g=groups[Math.floor((tool-1)/2)], p=(tool-1)%2;
    const keys=g[3+p], other=g[4-p];
    if (g===groups[2] && r[other[0]]!=null && r.tangent_z!==z) {
      $("notice").textContent="切线两点必须同层，请回到 Z"+r.tangent_z+" 或先清除切线。";return;
    }
    if (r[other[0]]===x && r[other[1]]===y) {
      $("notice").textContent="两点在 XY 平面重合，请重新取点。";return;
    }
    [r[keys[0]],r[keys[1]],r[keys[2]]]=[x,y,z];
    const ratings=["confidence","angle_confidence"];
    if (g===groups[0]) ratings.push("pole_confidence");
    if (g===groups[1]) ratings.push("chromatin_confidence");
    for (const key of ratings)
      if (r[key]==="unmeasurable") r[key]=$(key).value="";
  }
  change(); choose(tool<7 && tool%2 ? tool+1 : 0);
};
tabs.forEach((b,j)=>b.onclick=()=>{channel=j;update()});
$("lines").onchange=draw;
$("prev").onclick=()=>openRow(i-1);
$("next").onclick=()=>openRow(i+1);
$("jump").onchange=e=>openRow(Number(e.target.value));
$("slider").oninput=e=>layer(Number(e.target.value));
$("up").onclick=()=>layer(z+1);
$("down").onclick=()=>layer(z-1);
$("home").onclick=()=>layer(rows[i].z_best);
for (const k of ["first","best","last"]) $(k).onclick=()=>{
  const r=rows[i];
  if ((k==="first" && z>r.z_best) || (k==="last" && z<r.z_best)) {
    $("notice").textContent="主层必须位于首末层之间。"; return;
  }
  r["z_"+k]=z;
  r.z_first=Math.min(r.z_first,z);r.z_last=Math.max(r.z_last,z);
  change();update();
};
$("reset").onclick=()=>{
  if (confirm("恢复当前候选的原始坐标和标注？")) {rows[i]={...originals[i]};change();openRow(i)}
};
document.addEventListener("keydown",e=>{
  if (e.ctrlKey || e.metaKey || e.altKey || /INPUT|TEXTAREA|SELECT/.test(e.target.tagName)) return;
  const actions={ArrowRight:()=>openRow(i+1),ArrowLeft:()=>openRow(i-1),
    ArrowUp:()=>layer(z+1),ArrowDown:()=>layer(z-1),Escape:()=>choose(0)};
  if (actions[e.key]) {e.preventDefault();actions[e.key]()}
  if (/^[1-7]$/.test(e.key)) choose(Number(e.key));
});
function exportRows() {
  const byId=new Map(rows.map(r=>[r.cell_id,r]));
  const used=new Map();
  return rows.map((r,j)=>{
    const fail=message=>{openRow(j);throw Error(r.cell_id+" · "+message)};
    if (r.duplicate_of && (r.duplicate_of===r.cell_id || !byId.has(r.duplicate_of)
        || byId.get(r.duplicate_of).duplicate_of || byId.get(r.duplicate_of).status==="excluded"))
      fail("请选择一个有效且独立的代表编号。");
    if (!r.duplicate_of && r.status!=="excluded")
      for (const g of groups) if ((r[g[3][0]]==null)!==(r[g[4][0]]==null))
        fail(g[0]+" 仅有一个端点，请补齐或清除。");
    if (!r.duplicate_of && r.status==="confirmed") {
      for (const g of groups.slice(0,2)) {
        for (const xyz of [g[3],g[4]]) {
          if (r[xyz[0]]==null) continue;
          const point=g[0]+"/"+xyz.map(k=>r[k]).join(",");
          if (used.has(point)) fail("与 "+used.get(point)+" 共用 "+g[0]+" 端点，请修正配对或标记重复。");
          used.set(point,r.cell_id);
        }
      }
    }
    const result={...r};
    if (r.duplicate_of && result.status==="confirmed") result.status="review";
    if (changedRows.has(j)) {
      result.reader=(r.reader ? r.reader+" / " : "")+"offline edit";
      // The edited file is a set of inputs. Never preserve stale measurements.
      for (const key of columns)
        if (key.endsWith("_deg") || key.endsWith("_um") ||
            ["pole_distance_px","cross_z_channels","panel_file","roi_file"].includes(key)) result[key]=null;
    }
    return result;
  });
}
$("save").onclick=()=>{
  let data;
  try {data=exportRows()} catch(e) {$("notice").textContent=e.message;return}
  const quote=v=>'"'+String(v??"").replace(/"/g,'""')+'"';
  const csv=[columns.join(","),...data.map(r=>columns.map(k=>quote(r[k])).join(","))].join("\r\n");
  const url=URL.createObjectURL(new Blob(["\uFEFF",csv],{type:"text/csv;charset=utf-8"}));
  const a=document.createElement("a");
  a.href=url;a.download="points_reviewed.csv";document.body.append(a);a.click();a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),30000);
  dirty=false;
  $("dirty").textContent="已请求下载，请检查下载目录";
};
window.addEventListener("beforeunload",e=>{if(dirty){e.preventDefault();e.returnValue=""}});
openRow(0);
</script></html>"""
