import json

CDN = "https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"


def write_threejs(path, payload, title):
    data = json.dumps(payload, separators=(",", ":"))
    html = TEMPLATE.replace("__TITLE__", title)
    html = html.replace("__DATA__", data).replace("__CDN__", CDN)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(html, encoding="utf-8")
    return path


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
html,body{margin:0;height:100%;background:#fafaf7;font-family:system-ui,-apple-system,sans-serif;color:#2c2c2a}
#c{display:block;width:100%;height:100%}
#panel{position:fixed;left:10px;top:10px;background:rgba(255,255,255,.93);border:1px solid #d3d1c7;border-radius:10px;padding:9px 12px;font-size:12.5px;line-height:1.6;max-width:360px;max-height:92vh;overflow:auto}
#panel h1{font-size:14px;margin:0 0 5px;font-weight:600}
label{display:block;margin:1px 0}
.sw{display:inline-block;width:11px;height:11px;border-radius:3px;margin-right:4px;vertical-align:-1px;border:1px solid #999}
#info{font-size:11.5px;margin-top:6px;color:#444;border-top:1px solid #e3e1d8;padding-top:5px;min-height:2.6em;word-break:break-all}
</style></head><body>
<canvas id="c"></canvas>
<div id="panel">
<h1>__TITLE__</h1>
<label><input type="checkbox" id="surface" checked> <span class="sw" style="background:#e6e6e6"></span>surface <input type="checkbox" id="xray"> x-ray</label>
<label><input type="checkbox" id="edges" checked> <span class="sw" style="background:#555"></span>square edges</label>
<label><input type="checkbox" id="kX" checked> <span class="sw" style="background:#FF4040"></span>X detectors</label>
<label><input type="checkbox" id="kZ" checked> <span class="sw" style="background:#4DA6FF"></span>Z detectors</label>
<label><input type="checkbox" id="kmixed" checked> <span class="sw" style="background:#9467bd"></span>mixed detectors</label>
<label><input type="checkbox" id="klogical" checked> <span class="sw" style="background:#2CA02C"></span>logical observables</label>
<label><input type="checkbox" id="frames" checked> <span class="sw" style="background:#333"></span>frames</label>
<label><input type="checkbox" id="data" checked> <span class="sw" style="background:#111;border-radius:50%"></span>data qubits</label>
<label><input type="checkbox" id="anc" checked> <span class="sw" style="background:#8c8c8c"></span>ancilla qubits</label>
<label><input type="checkbox" id="spin"> spin</label>
<div id="info">click a region or a qubit to see what it is; drag to rotate, wheel to zoom</div>
</div>
<script src="__CDN__"></script>
<script>
const DATA = __DATA__;
const canvas=document.getElementById('c');
const renderer=new THREE.WebGLRenderer({canvas,antialias:true}); renderer.setPixelRatio(Math.min(2,window.devicePixelRatio));
const scene=new THREE.Scene(); scene.background=new THREE.Color(0xfafaf7);
const R=DATA.radius;
const camera=new THREE.PerspectiveCamera(45,2,0.01*R,100*R);
scene.add(new THREE.HemisphereLight(0xffffff,0x888888,0.9)); const dl=new THREE.DirectionalLight(0xffffff,0.5); dl.position.set(1,-2,3); scene.add(dl);
const group=new THREE.Group(); scene.add(group);
const [cx,cy,cz]=DATA.center; group.position.set(0,0,0);
function buf(flat){const f=new Float32Array(flat.length); for(let i=0;i<flat.length;i++) f[i]=flat[i]-DATA.center[i%3]; return f;}
const surfGroup=new THREE.Group(); group.add(surfGroup); const surfMats=[];
DATA.surfaces.forEach(sq=>{const rows=sq.rows,cols=sq.cols; const g=new THREE.BufferGeometry();
  g.setAttribute('position',new THREE.BufferAttribute(buf(sq.P),3)); const idx=[];
  for(let r=0;r<rows-1;r++)for(let c=0;c<cols-1;c++){const a=r*cols+c,b=a+1,cc=a+cols,d=cc+1;idx.push(a,b,d,a,d,cc);}
  g.setIndex(idx); g.computeVertexNormals();
  const m=new THREE.MeshLambertMaterial({color:0xe6e6e6,side:THREE.DoubleSide,transparent:true,opacity:1}); surfMats.push(m);
  surfGroup.add(new THREE.Mesh(g,m));});
function segments(polys,color,width){const arr=[]; polys.forEach(pl=>{for(let i=1;i<pl.length;i++){arr.push(...pl[i-1],...pl[i]);}});
  const g=new THREE.BufferGeometry(); g.setAttribute('position',new THREE.BufferAttribute(buf(arr),3));
  return new THREE.LineSegments(g,new THREE.LineBasicMaterial({color}));}
const edgeLines=segments(DATA.edges,0x555555); group.add(edgeLines);
const frameLines=segments(DATA.frames,0x333333); group.add(frameLines);
const regionMeshes={}; const COLORS={X:0xFF4040,Z:0x4DA6FF,mixed:0x9467bd,logical:0x2CA02C};
for(const kind in DATA.regions){const r=DATA.regions[kind]; if(!r.pos.length) continue;
  const g=new THREE.BufferGeometry(); g.setAttribute('position',new THREE.BufferAttribute(buf(r.pos),3)); g.setIndex(r.index);
  const bias={X:-2,Z:-4,mixed:-6,logical:-8}[kind];
  const mesh=new THREE.Mesh(g,new THREE.MeshBasicMaterial({color:COLORS[kind],side:THREE.DoubleSide,polygonOffset:true,polygonOffsetFactor:bias,polygonOffsetUnits:bias}));
  mesh.userData={kind,labels:r.label}; regionMeshes[kind]=mesh; group.add(mesh);}
const tubeGroups={};
for(const kind in DATA.lines){const grp=new THREE.Group(); tubeGroups[kind]=grp; group.add(grp);
  DATA.lines[kind].forEach(pl=>{if(pl.length<2) return; const pts=pl.map(p=>new THREE.Vector3(p[0]-cx,p[1]-cy,p[2]-cz));
    const curve=new THREE.CatmullRomCurve3(pts,false,'catmullrom',0); const g=new THREE.TubeGeometry(curve,Math.max(4,pl.length*2),0.0035*R,6,false);
    grp.add(new THREE.Mesh(g,new THREE.MeshBasicMaterial({color:COLORS[kind]})));});}
function instanced(points,geo,color){const m=new THREE.InstancedMesh(geo,new THREE.MeshLambertMaterial({color}),points.length); const o=new THREE.Object3D();
  points.forEach((p,i)=>{o.position.set(p[0]-cx,p[1]-cy,p[2]-cz); o.updateMatrix(); m.setMatrixAt(i,o.matrix);}); m.instanceMatrix.needsUpdate=true; return m;}
const s=0.009*R;
const dataQ=instanced(DATA.qubits.data,new THREE.SphereGeometry(s,10,10),0x111111); dataQ.userData={labels:DATA.qlabels.data}; group.add(dataQ);
const ancQ=instanced(DATA.qubits.ancilla,new THREE.BoxGeometry(1.6*s,1.6*s,1.6*s),0x8c8c8c); ancQ.userData={labels:DATA.qlabels.ancilla}; group.add(ancQ);
const dotMeshes={}; for(const kind in DATA.dots){const d=DATA.dots[kind]; if(!d.pos.length) continue; const m=instanced(d.pos,new THREE.SphereGeometry(1.3*s,10,10),COLORS[kind]); m.userData={labels:d.label}; dotMeshes[kind]=m; group.add(m);}
const $=id=>document.getElementById(id);
$('surface').onchange=e=>surfGroup.visible=e.target.checked;
$('xray').onchange=e=>surfMats.forEach(m=>{m.opacity=e.target.checked?0.4:1; m.depthWrite=!e.target.checked;});
$('edges').onchange=e=>edgeLines.visible=e.target.checked; $('frames').onchange=e=>frameLines.visible=e.target.checked;
for(const kind of ['X','Z','mixed','logical']){$('k'+kind).onchange=e=>{if(regionMeshes[kind]) regionMeshes[kind].visible=e.target.checked; if(tubeGroups[kind]) tubeGroups[kind].visible=e.target.checked; if(dotMeshes[kind]) dotMeshes[kind].visible=e.target.checked;};}
$('data').onchange=e=>dataQ.visible=e.target.checked; $('anc').onchange=e=>ancQ.visible=e.target.checked;
const ray=new THREE.Raycaster(); const mouse=new THREE.Vector2(); let downAt=null;
canvas.addEventListener('pointerdown',e=>{downAt=[e.clientX,e.clientY];});
canvas.addEventListener('pointerup',e=>{if(!downAt) return; const moved=Math.hypot(e.clientX-downAt[0],e.clientY-downAt[1]); downAt=null; if(moved>4) return;
  const r=canvas.getBoundingClientRect(); mouse.x=((e.clientX-r.left)/r.width)*2-1; mouse.y=-((e.clientY-r.top)/r.height)*2+1; ray.setFromCamera(mouse,camera);
  const targets=[...Object.values(regionMeshes),...Object.values(dotMeshes),dataQ,ancQ].filter(o=>o.visible);
  const hits=ray.intersectObjects(targets); if(!hits.length){$('info').textContent='(nothing here)'; return;}
  const h=hits[0]; let txt;
  if(h.instanceId!==undefined) txt=h.object.userData.labels[h.instanceId]; else txt=DATA.labels[h.object.userData.labels[h.faceIndex]];
  $('info').textContent=txt;});
let drag=false,lx=0,ly=0,rotZ=0.3,rotX=-0.5,dist=3.2*R,pinch=null;
canvas.addEventListener('pointerdown',e=>{drag=true;lx=e.clientX;ly=e.clientY;});
window.addEventListener('pointerup',()=>drag=false);
window.addEventListener('pointermove',e=>{if(!drag)return; rotZ+=(e.clientX-lx)*0.01; rotX+=(e.clientY-ly)*0.01; rotX=Math.max(-1.6,Math.min(1.6,rotX)); lx=e.clientX;ly=e.clientY;});
canvas.addEventListener('wheel',e=>{e.preventDefault(); dist*=Math.exp(e.deltaY*0.001); dist=Math.max(0.6*R,Math.min(12*R,dist));},{passive:false});
canvas.addEventListener('touchstart',e=>{if(e.touches.length===2){pinch=Math.hypot(e.touches[0].clientX-e.touches[1].clientX,e.touches[0].clientY-e.touches[1].clientY);}},{passive:true});
canvas.addEventListener('touchmove',e=>{if(e.touches.length===2&&pinch){const d=Math.hypot(e.touches[0].clientX-e.touches[1].clientX,e.touches[0].clientY-e.touches[1].clientY); dist*=pinch/d; pinch=d; drag=false;}},{passive:true});
canvas.addEventListener('touchend',()=>{pinch=null;});
function resize(){const w=canvas.clientWidth,h=canvas.clientHeight; if(canvas.width!==Math.floor(w*renderer.getPixelRatio())||canvas.height!==Math.floor(h*renderer.getPixelRatio())){renderer.setSize(w,h,false); camera.aspect=w/h; camera.updateProjectionMatrix();}}
function animate(){requestAnimationFrame(animate); resize(); if($('spin').checked&&!drag) rotZ+=0.003; group.rotation.set(rotX,0,rotZ); camera.position.set(0,-dist,dist*0.3); camera.up.set(0,0,1); camera.lookAt(0,0,0); renderer.render(scene,camera);}
animate();
</script></body></html>
"""
