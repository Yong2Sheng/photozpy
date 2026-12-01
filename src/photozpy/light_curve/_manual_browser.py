"""A standalone browser brush for notebook sessions without a live canvas."""

from hashlib import sha256
from html import escape
import json
import math


def exposure_fingerprint(field, source, origin, midpoints):
    """Identify the exact exposure timeline used by an exported selection."""
    payload = json.dumps([field, source, origin, list(midpoints)])
    return sha256(payload.encode()).hexdigest()


def read_brush_export(content, fingerprint):
    """Return elapsed-second boundaries from the matching timeline."""
    data = json.loads(bytes(content))
    if not isinstance(data, dict) or data.get('timeline') != fingerprint:
        raise ValueError('This selection file belongs to a different exposure timeline.')
    intervals = data.get('intervals')
    if not isinstance(intervals, list) or not intervals:
        raise ValueError('Draw at least one interval before importing.')
    for row in intervals:
        if (not isinstance(row, list) or len(row) != 2
                or any(type(value) not in (int, float) or not math.isfinite(value) for value in row)
                or row[0] >= row[1]):
            raise ValueError('The selection file contains invalid interval boundaries.')
    return intervals


def brush_frame(midpoints, fingerprint, intervals):
    """Embed a sandboxed, offline SVG editor without a Jupyter extension."""
    payload = json.dumps({
        'times': list(midpoints), 'timeline': fingerprint, 'initial': intervals,
    }, allow_nan=False)
    page = _BRUSH_PAGE.replace('/* DATA */', payload)
    return (
        '<iframe title="Manual binning timeline" sandbox="allow-scripts allow-downloads" '
        'style="display:block;width:100%;height:222px;border:0" '
        f'srcdoc="{escape(page, quote=True)}"></iframe>'
    )


_BRUSH_PAGE = r"""<!doctype html><html lang="en"><meta charset="utf-8">
<style>
body{font:14px system-ui,sans-serif;color:#24364b;margin:5px 2px}
svg{display:block;width:100%;height:133px;touch-action:none;user-select:none}
button{font:inherit;margin:0 5px 0 0;padding:4px 8px}
.controls{display:flex;align-items:center;gap:4px;flex-wrap:wrap}
#status{margin:4px 0;min-height:20px}
</style>
<p style="margin:0">Drag across the blue exposure row to add a bin. Zoom with the mouse wheel.</p>
<svg id="chart" role="img" aria-label="Exposure timeline and selected bins"></svg>
<div class="controls">
  <button id="undo">Undo last</button><button id="clear">Clear</button>
  <button id="reset">Reset zoom</button><button id="export">Download intervals</button>
</div>
<p id="status" role="status"></p>
<script>
const data = /* DATA */;
const svg = document.querySelector('#chart');
const status = document.querySelector('#status');
const button = id => document.querySelector('#' + id);
const full = [data.times[0], data.times.at(-1)];
const padding = Math.max(1, (full[1] - full[0]) * .025);
full[0] -= padding;
full[1] += padding;
let view = full.slice(), intervals = data.initial.slice(), drag = null, notice = '';
const left = 24, right = 760;
const px = t => left + (t - view[0]) / (view[1] - view[0]) * (right - left);
const time = x => view[0] + (x - left) / (right - left) * (view[1] - view[0]);
const count = (a,b) => data.times.filter(t => a <= t && t < b).length;
svg.setAttribute('viewBox', '0 0 784 133');
svg.setAttribute('preserveAspectRatio', 'none');
function mark(tag, attrs, text) {
  const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [key,value] of Object.entries(attrs)) el.setAttribute(key,value);
  if (text) el.textContent = text;
  svg.append(el);
}
function label(seconds) {
  return (seconds < 0 ? '−' : '') + Math.abs(seconds).toFixed(0) + ' s';
}
function position(e) {
  const r = svg.getBoundingClientRect();
  return [Math.max(left,Math.min(right,(e.clientX-r.left)/r.width*784)),(e.clientY-r.top)/r.height*133];
}
function render() {
  svg.replaceChildren();
  mark('rect',{x:left,y:9,width:right-left,height:48,rx:4,fill:'#e9f3fc',cursor:'crosshair'});
  for (const t of data.times) if (t >= view[0] && t <= view[1]) {
    const assigned = intervals.some(([a,b]) => a <= t && t < b);
    mark('line',{x1:px(t),x2:px(t),y1:22,y2:45,stroke:assigned?'#164775':'#387bb6',
                 'stroke-width':1.4,'pointer-events':'none'});
  }
  const heights = intervals.map(([a,b]) => count(a,b));
  const peak = Math.max(1,...heights);
  intervals.forEach(([a,b],i) => {
    const x = Math.max(left,px(a)), end = Math.min(right,px(b));
    if (end > x) {
      mark('rect',{x,y:9,width:end-x,height:48,fill:'#174677',opacity:.14,'pointer-events':'none'});
      const height = 32 * heights[i] / peak;
      mark('rect',{x,y:96-height,width:end-x,height,fill:'#387bb6'});
    }
  });
  if (drag) {
    mark('rect',{x:Math.min(drag.a,drag.b),y:9,width:Math.abs(drag.a-drag.b),height:48,
                 fill:'#174677',opacity:.35,'pointer-events':'none'});
  }
  mark('line',{x1:left,x2:right,y1:96,y2:96,stroke:'#a6b6c8'});
  for(let i=0;i<=4;i++){
    const x = left+(right-left)*i/4;
    mark('text',{x,y:113,'text-anchor':'middle',fill:'#43576c'},label(time(x)));
  }
  mark('text',{x:392,y:130,'text-anchor':'middle',fill:'#43576c'},'Elapsed time from first exposure midpoint');
  const assigned = heights.reduce((a,b)=>a+b,0);
  const live = drag ? ' · Selecting '+count(time(Math.min(drag.a,drag.b)),time(Math.max(drag.a,drag.b)))+' exposures' : '';
  status.textContent = notice || intervals.length+' bins · '+assigned+' of '+data.times.length+' exposures assigned'+live;
  button('export').disabled = !intervals.length;
  button('undo').disabled = !intervals.length;
}
svg.addEventListener('pointerdown', e => {
  const [x,y]=position(e);
  if (e.button!==0 || y<9 || y>57) return;
  notice=''; drag={a:x,b:x,id:e.pointerId}; svg.setPointerCapture(e.pointerId); render();
});
svg.addEventListener('pointermove', e => {
  if (!drag || drag.id!==e.pointerId) return;
  drag.b=position(e)[0]; render();
});
svg.addEventListener('pointerup', e => {
  if (!drag || drag.id!==e.pointerId) return;
  const x=position(e)[0], a=time(Math.min(drag.a,x)), b=time(Math.max(drag.a,x));
  drag=null;
  if (!count(a,b)) notice='This range contains no exposure midpoints.';
  else if (intervals.some(([start,end])=>a<end && start<b)) notice='This range overlaps an existing bin.';
  else intervals.push([a,b]);
  render();
});
svg.addEventListener('pointercancel', () => {drag=null;render();});
svg.addEventListener('wheel', e => {
  e.preventDefault();
  if(drag) return;
  const span=view[1]-view[0], desired=Math.max(Math.min(1,full[1]-full[0]),
    Math.min(full[1]-full[0],span*(e.deltaY>0?1.3:.77)));
  const ratio=(position(e)[0]-left)/(right-left);
  const start=Math.max(full[0],Math.min(full[1]-desired,view[0]+ratio*(span-desired)));
  view=[start,start+desired];render();
},{passive:false});
button('undo').onclick=()=>{intervals.pop();notice='';render();};
button('clear').onclick=()=>{intervals=[];notice='';render();};
button('reset').onclick=()=>{view=full.slice();render();};
button('export').onclick=()=>{
  const url=URL.createObjectURL(new Blob([JSON.stringify({timeline:data.timeline,intervals})],
    {type:'application/json'}));
  const link=document.createElement('a');link.href=url;link.download='photozpy-intervals.json';
  document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
  notice='Import the downloaded file using Import intervals below the chart.';render();
};
render();
</script></html>"""
