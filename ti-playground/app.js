// TI field playground. Units: millimetres, mA, V/m. Axes: x = right, y = front, z = up.
{
const $ = id => document.getElementById(id);
const PRESETS = [
  // [button, settings]
  ['Left hippocampus', {e:['e1','e2','e3','e4'], i:[2,2], p:[-28,-23,-16], cut:2, dir:'best'}],
  ['Steer forwards', {e:['e1','e2','e3','e4'], i:[1,3], p:[-28,-23,-16], cut:2, dir:'best'}],
  ['Steer backwards', {e:['e1','e2','e3','e4'], i:[3,1], p:[-28,-23,-16], cut:2, dir:'best'}],
  ['Cross over motor cortex', {e:['C1','C5','F3','P3'], i:[2,2], p:[-55,-25,60], cut:2, whole:true, dir:'best'}],
  ['Cross over whole head', {e:['T7','T8','Fpz','Oz'], i:[2,2], p:[0,-20,8], cut:2, dir:'x'}],
];
const S = {e:['e1','e2','e3','e4'], i:[2,2], p:[-28,-23,-16], cut:2, dir:'best', view:'ti', fc:2000, df:10, min:0, max:.6, auto:true, rel:false, course:0, lock:false, side:1, whole:false, spots:true, lesson:-1, az:45, ti:0, slot:0};
let H, E1, E2, V;                      // head data, the two fields and the displayed map on the grid

// ---------- data ----------
const bytes = s => Uint8Array.from(atob(s), c => c.charCodeAt(0)).buffer;
async function load() {
  const r = await fetch('head.json');
  if (!r.ok) throw Error('HTTP ' + r.status);
  const rd = r.body.getReader(), parts = []; let n = 0;
  for (;;) { const {done, value} = await rd.read(); if (done) break; parts.push(value); n += value.length;
    $('load').textContent = `Loading the head model: ${(n/1e6).toFixed(1)} of about 6 MB`; }
  const d = JSON.parse(await new Blob(parts).text());
  d.fields = new Int8Array(bytes(d.fields)); d.scale = new Float32Array(bytes(d.scale)); d.near = new Uint16Array(bytes(d.near)); d.inside = new Uint8Array(bytes(d.inside));
  for (const k of ['pialV','headV']) d[k] = Float32Array.from(new Int16Array(bytes(d[k])), x => x/100);
  for (const k of ['pialF','headF']) d[k] = new Uint16Array(bytes(d[k]));
  return d;
}
const SQ = new Float32Array(256); for (let i = -128; i < 128; i++) SQ[i & 255] = Math.sign(i) * (i/127)**2;

// field of a pair, at every brain grid point: current x (lead of "from" - lead of "to")
function pairField(a, b, mA) {
  const n = H.n*3, A = H.labels.indexOf(a)*n, B = H.labels.indexOf(b)*n, out = new Float32Array(n);
  for (let k = 0; k < n; k++) out[k] = mA * H.scale[(k/3)|0] * (SQ[H.fields[A+k] & 255] - SQ[H.fields[B+k] & 255]);
  return out;
}
// ---------- TI ----------
// largest peak-to-trough envelope change over all directions (Grossman et al. 2017)
function tiMax(ax,ay,az,bx,by,bz) {
  if (ax*bx+ay*by+az*bz < 0) { bx=-bx; by=-by; bz=-bz; }
  let A = Math.hypot(ax,ay,az), B = Math.hypot(bx,by,bz);
  if (A < B) { let t; t=ax;ax=bx;bx=t; t=ay;ay=by;by=t; t=az;az=bz;bz=t; t=A;A=B;B=t; }
  const dot = ax*bx+ay*by+az*bz;
  if (B*B <= dot) return 2*B;
  const dx=ax-bx, dy=ay-by, dz=az-bz;
  return 2*Math.hypot(by*dz-bz*dy, bz*dx-bx*dz, bx*dy-by*dx) / (Math.hypot(dx,dy,dz) || 1e-12);
}
const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2], len = a => Math.hypot(...a), unit = a => { const l = len(a) || 1; return a.map(x => x/l); };
// the direction that reaches tiMax always lies in the plane of the two fields
function bestDir(a, b) {
  const u = unit(len(a) ? a : b); let w = b.map((x,i) => x - dot(b,u)*u[i]);
  if (len(w) < 1e-6*(len(b)||1)) return u;
  w = unit(w); let best = -1, d = u;
  for (let k = 0; k < 720; k++) { const t = k*Math.PI/720, v = u.map((x,i) => x*Math.cos(t)+w[i]*Math.sin(t)), m = Math.min(Math.abs(dot(a,v)), Math.abs(dot(b,v))); if (m > best+1e-12) { best = m; d = v; } }
  return d;
}
function fixedDir() {
  if (S.dir === 'f1' || S.dir === 'f2') { const f = vecAt(S.dir === 'f1' ? E1 : E2, S.p); return len(f) ? unit(f) : [1,0,0]; }   // the way that field points at the probe
  if (S.dir === 'x') return [1,0,0]; if (S.dir === 'y') return [0,1,0]; if (S.dir === 'z') return [0,0,1];
  const a = S.az*Math.PI/180, t = S.ti*Math.PI/180; return [Math.cos(a)*Math.cos(t), Math.sin(a)*Math.cos(t), Math.sin(t)];
}
// ---------- grid lookups ----------
function corners(x,y,z,f) {
  const [nx,ny,nz] = H.dim, o = H.origin, c = (v,n) => Math.max(0, Math.min(n-1.001, v));
  const gx=c((x-o[0])/5,nx), gy=c((y-o[1])/5,ny), gz=c((z-o[2])/5,nz), i=gx|0, j=gy|0, k=gz|0, u=gx-i, v=gy-j, w=gz-k;
  for (let q = 0; q < 8; q++) { const a=q&1, b=q>>1&1, d=q>>2; f(((i+a)*ny+j+b)*nz+k+d, (a?u:1-u)*(b?v:1-v)*(d?w:1-w)); }
}
function vecAt(F, p) { const r=[0,0,0]; corners(...p, (g,w) => { const n=H.near[g]*3; r[0]+=w*F[n]; r[1]+=w*F[n+1]; r[2]+=w*F[n+2]; }); return r; }
function mapAt(x,y,z) { let r=0; corners(x,y,z,(g,w) => { r += w*V[H.near[g]]; }); return r; }
function inAt(x,y,z) { let r=0; const o=H.origin; for (let i=0;i<3;i++) { const v=[x,y,z][i]; if (v<o[i]-3 || v>o[i]+5*(H.dim[i]-1)+3) return 0; } corners(x,y,z,(g,w) => { r += w*H.inside[g]; }); return r; }

const STOPS = [[68,1,84],[72,40,120],[62,73,137],[49,104,142],[38,130,142],[31,158,137],[53,183,121],[110,206,88],[181,222,43],[253,231,37]];
const LUT = new Uint8Array(768); for (let i=0;i<256;i++) { const t=i/255*9, k=Math.min(8,t|0), f=t-k; for (let c=0;c<3;c++) LUT[i*3+c] = STOPS[k][c]*(1-f)+STOPS[k+1][c]*f; }

// colour of a map value: grey below the minimum, the scale's last colour above the maximum
const GREY=[158,152,170];
function shade(v,out,o) { if (S.min>0 && v<S.min) { out[o]=GREY[0]; out[o+1]=GREY[1]; out[o+2]=GREY[2]; return; } const q=Math.max(0,Math.min(255,(v-S.min)/(S.max-S.min)*255|0))*3; out[o]=LUT[q]; out[o+1]=LUT[q+1]; out[o+2]=LUT[q+2]; }

// ---------- 3D scene ----------
let ren, cam, scene, orbit, cap, capTex, capCtx, contour, pial, probe, arrows=[], stick, dots=[], turning=false, dirty=true;
const tags = ['','','','','Nose'].map(x => { const s=document.createElement('span'); s.className='tag'; s.textContent=x; $('stage').append(s); return s; });
const clip = new THREE.Plane(new THREE.Vector3(0,0,-1), 0), stage = $('stage');
const W = 200, HH = 240, EXT = [[-122,82],[-122,82],[-122,82]];
const v3 = a => new THREE.Vector3(...a), css = n => { const s=document.createElement('i'); s.style.color=`var(${n})`; document.body.append(s); const c=getComputedStyle(s).color; s.remove(); return new THREE.Color(c); };
// slice layout: [horizontal axis, vertical axis, half-size]; both spans cover the whole brain
const AX = {2:[0,1], 1:[0,2], 0:[1,2]}, RANGE = [[-90,90],[-124,90],[-82,98]];
const col = {};
function build() {
  ren = new THREE.WebGLRenderer({antialias:true, alpha:true}); ren.localClippingEnabled = true; ren.setPixelRatio(Math.min(devicePixelRatio,2)); stage.prepend(ren.domElement);
  ren.domElement.tabIndex = 0; ren.domElement.setAttribute('role','application'); ren.domElement.setAttribute('aria-label','3D head. Drag to turn it. Arrow keys move the probe within the slice, Page Up and Page Down move it through.');
  scene = new THREE.Scene(); cam = new THREE.PerspectiveCamera(32,1,10,3000); cam.up.set(0,0,1);
  orbit = new THREE.OrbitControls(cam, ren.domElement); orbit.target.set(0,-14,-6); orbit.enablePan = false; orbit.minDistance = 250; orbit.maxDistance = 900; orbit.addEventListener('change', () => { dirty = true; if (turning) follow(); });
  orbit.addEventListener('start', () => turning = true); orbit.addEventListener('end', () => turning = false);
  scene.add(new THREE.HemisphereLight(0xffffff,0x8a80a0,.75)); const sun = new THREE.DirectionalLight(0xffffff,.55); sun.position.set(-1,1,2); scene.add(sun);
  const mesh = (v,f,m) => { const g=new THREE.BufferGeometry(); g.setAttribute('position',new THREE.BufferAttribute(v,3)); g.setIndex(new THREE.BufferAttribute(f,1)); g.computeVertexNormals(); const o=new THREE.Mesh(g,m); scene.add(o); return o; };
  pial = mesh(H.pialV, H.pialF, new THREE.MeshLambertMaterial({vertexColors:true, side:THREE.DoubleSide, clippingPlanes:[clip]}));
  pial.geometry.setAttribute('color', new THREE.BufferAttribute(new Float32Array(H.pialV.length),3));
  const skin = mesh(H.headV, H.headF, new THREE.MeshLambertMaterial({color:0xb9a6c9, transparent:true, opacity:.2, depthWrite:false})); skin.renderOrder = 5;
  const cv = document.createElement('canvas'); cv.width=W; cv.height=HH; capCtx = cv.getContext('2d'); capTex = new THREE.CanvasTexture(cv); capTex.minFilter = THREE.LinearFilter; capTex.generateMipmaps = false;
  cap = new THREE.Mesh(new THREE.BufferGeometry(), new THREE.MeshBasicMaterial({map:capTex, transparent:true, alphaTest:.5, side:THREE.DoubleSide}));
  cap.geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(12),3)); cap.geometry.setAttribute('uv', new THREE.BufferAttribute(new Float32Array([0,0,1,0,1,1,0,1]),2)); cap.geometry.setIndex([0,1,2,0,2,3]); cap.frustumCulled = false; scene.add(cap);
  contour = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({color:0x000000, transparent:true, opacity:.45})); contour.frustumCulled = false; scene.add(contour);
  const ball = new THREE.SphereGeometry(1,20,14);
  H.el.forEach((p,i) => { const m = new THREE.Mesh(ball, new THREE.MeshLambertMaterial({transparent:true})); m.position.set(...p); m.userData.i = i; scene.add(m); dots.push(m); });
  probe = new THREE.Mesh(ball, new THREE.MeshBasicMaterial({color:0xffffff, depthTest:false, transparent:true})); probe.scale.setScalar(3.6); probe.renderOrder = 9; scene.add(probe);
  const ring = new THREE.Mesh(ball, new THREE.MeshBasicMaterial({color:0x1d1930, depthTest:false, transparent:true})); ring.scale.setScalar(1.35); ring.renderOrder = 8; probe.add(ring);
  stick = new THREE.Mesh(new THREE.CylinderGeometry(1,1,1,10), new THREE.MeshBasicMaterial({color:0xffffff, depthTest:false, transparent:true})); stick.renderOrder = 7; scene.add(stick);
  for (let k=0;k<2;k++) { const g = new THREE.Group(), mat = new THREE.MeshBasicMaterial({depthTest:false, transparent:true}), a = new THREE.Mesh(new THREE.CylinderGeometry(1.3,1.3,1,10), mat), b = new THREE.Mesh(new THREE.ConeGeometry(3.6,8,14), mat); a.renderOrder=b.renderOrder=8; g.add(a,b); g.userData={a,b,mat}; scene.add(g); arrows.push(g); }
  look(); new ResizeObserver(size).observe(stage); size(); theme();
  new MutationObserver(theme).observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']}); matchMedia('(prefers-color-scheme:dark)').addEventListener('change', theme);
  (function loop(){ requestAnimationFrame(loop); if (dirty) { dirty = false; ren.render(scene,cam); label(); } })();
  pointer();
}
// names beside the electrodes in use, pushed outwards from the middle of the head
const hips = ['Front','Middle','Back'].map((x,k) => { const s=document.createElement('span'); s.className='hip'; const b=document.createElement('b'); b.textContent=x; b.style.top=(k-1)*11+'px'; s.append(b); $('stage').append(s); return s; });
const marks = ['Equal currents','Centre now'].map((x,k) => { const s=document.createElement('span'); s.className='mark'+(k?' now':''); s.textContent=x; $('stage').append(s); return s; });
const rings = Array.from({length:6}, () => { const s=document.createElement('span'); s.className='spot'; $('stage').append(s); return s; });
function label() {
  const w=stage.clientWidth, h=stage.clientHeight, at=p => { const q=v3(p).project(cam); return [(q.x+1)/2*w,(1-q.y)/2*h]; }, c=at([0,-14,-6]);
  hips.forEach((s,k) => { s.style.display = S.hip && S.lesson>=0 ? '' : 'none'; const q=at(HIP[k][1]); s.style.transform=`translate(${q[0]}px,${q[1]}px)`; });
  const go=S.lesson>=0 && S.from && blob; marks.forEach((s,k) => { s.style.display = go && !S.whole && !S.hip && (k || len(blob.p.map((x,c)=>x-S.from[c]))>12) ? '' : 'none'; if (go) { const q=at(k ? blob.p : S.from); s.style.transform=`translate(${q[0]}px,${q[1]}px)`; } });
  const eye=cam.position.clone().sub(orbit.target).normalize();
  rings.forEach((s,k) => { const o=spots[k]; s.style.display = o && (!S.whole || v3(o.p).sub(orbit.target).normalize().dot(eye)>0) ? '' : 'none'; if (!o) return; const q=at(o.p); s.textContent=o.v.toFixed(2); s.style.transform=`translate(${q[0]}px,${q[1]}px)`; });
  tags.forEach((s,k) => { const q=at(k<4 ? H.el[H.labels.indexOf(S.e[k])] : [0,104,-38]), d=Math.hypot(q[0]-c[0],q[1]-c[1])||1, o=k<4?26:12; if (k<4) { const n=v3(H.el[H.labels.indexOf(S.e[k])]).sub(orbit.target).normalize(); s.style.opacity = n.dot(cam.position.clone().sub(orbit.target).normalize())<-.35 ? .5 : 1; }
    s.style.transform=`translate(-50%,-50%) translate(${q[0]+(q[0]-c[0])/d*o}px,${q[1]+(q[1]-c[1])/d*o}px)`; });
}
function size() { const w=stage.clientWidth, h=stage.clientHeight; ren.setSize(w,h); cam.aspect=w/h; cam.fov = w<h ? 40 : 32; cam.updateProjectionMatrix(); dirty = true; }
// keep the slice facing the viewer, and cut the brain away on the viewer's side of it
function follow() {
  if (S.whole) return;
  const d=cam.position.clone().sub(orbit.target).normalize().toArray(), k=[0,1,2].reduce((a,b) => Math.abs(d[b])>Math.abs(d[a]) ? b : a);
  const cut = Math.abs(d[k]) > Math.abs(d[S.cut])*1.15 ? k : S.cut, side = d[cut]<0 ? -1 : 1;
  if (cut!==S.cut || side!==S.side) { S.cut=cut; S.side=side; if (S.rel) map(); else { slice(); probeUpdate(); controls(); } }
}
function look() { S.side=1; const d = S.whole ? [-420,-170,360] : {2:[-110,-250,500], 1:[-200,520,170], 0:[540,130,170]}[S.cut]; cam.position.set(...d).add(orbit.target); orbit.update(); dirty = true; }
function theme() { col.one=css('--one'); col.two=css('--two'); col.ink=css('--ink'); col.soft=css('--soft'); paintDots(); arrows[0].userData.mat.color.copy(col.one); arrows[1].userData.mat.color.copy(col.two); scopes(); dirty = true; }
function paintDots() { dots.forEach((m,i) => { const k = S.e.indexOf(H.labels[i]); m.material.color.copy(k<0 ? col.soft : k<2 ? col.one : col.two); m.material.opacity = k<0 ? .5 : 1; m.scale.setScalar(k<0 ? 2.6 : 6); m.visible = k>=0 || !/^e\d$/.test(H.labels[i]); });
  tags.forEach((s,k) => { if (k<4) { s.textContent=S.e[k]; s.style.color=k<2?'var(--one)':'var(--two)'; } }); dirty = true; }

function pointer() {
  const ray = new THREE.Raycaster(), m = new THREE.Vector2(), el = ren.domElement; let down=null, drag=false;
  const aim = e => { const r=el.getBoundingClientRect(); m.set((e.clientX-r.left)/r.width*2-1, 1-(e.clientY-r.top)/r.height*2); ray.setFromCamera(m,cam); return r; };
  // nearest electrode to the pointer on screen, ignoring ones hidden behind the head
  const pick = e => { const r=aim(e); let best=null, bd=e.pointerType==='touch'?22:13; const c=cam.position.clone().sub(orbit.target).normalize();
    dots.forEach(d => { if (!d.visible) return; const n=d.position.clone().sub(orbit.target).normalize(); if (n.dot(c)<-.35) return; const q=d.position.clone().project(cam), x=Math.hypot((q.x+1)/2*r.width-(e.clientX-r.left),(1-q.y)/2*r.height-(e.clientY-r.top)); if (x<bd) { bd=x; best=d; } }); return best; };
  const plane = new THREE.Plane(), hit = new THREE.Vector3();
  const onSlice = () => { if (S.whole) { const h=ray.intersectObject(pial)[0]; if (!h) return null; const q=h.point.toArray(), c=[0,-14,10]; return q.map((x,k) => x+(c[k]-x)*.05); } const n=[0,0,0]; n[S.cut]=1; plane.set(v3(n), -S.p[S.cut]); if (!ray.ray.intersectPlane(plane,hit)) return null; const p=hit.toArray(); p[S.cut]=S.p[S.cut]; return p; };
  const nearProbe = e => { const r=el.getBoundingClientRect(), q=probe.position.clone().project(cam); return Math.hypot((q.x+1)/2*r.width-(e.clientX-r.left),(1-q.y)/2*r.height-(e.clientY-r.top)) < (e.pointerType==='touch'?30:18); };
  const move = p => { if (p) goTo(p); };
  el.addEventListener('pointerdown', e => { down=[e.clientX,e.clientY]; if (nearProbe(e)) { drag=true; orbit.enabled=false; el.setPointerCapture(e.pointerId); } }, true);
  el.addEventListener('pointermove', e => { if (drag) { aim(e); move(onSlice()); return; }
    const d = e.buttons ? null : pick(e), t=$('tip'); el.style.cursor = d ? 'pointer' : nearProbe(e) ? 'grab' : ''; t.style.display = d ? 'block' : 'none';
    if (d) { const q=d.position.clone().project(cam); t.textContent=H.labels[d.userData.i]; t.style.left=(q.x+1)/2*stage.clientWidth+'px'; t.style.top=(1-q.y)/2*stage.clientHeight+'px'; } });
  el.addEventListener('pointerleave', () => $('tip').style.display='none');
  const up = e => { const still = down && Math.hypot(e.clientX-down[0],e.clientY-down[1])<5; if (still && !drag && e.type==='pointerup') { const d=pick(e); if (d) place(H.labels[d.userData.i]); else { const p=onSlice(); if (p && inAt(...p)>.5) goTo(p); } } drag=false; down=null; orbit.enabled=true; };
  el.addEventListener('pointerup', up); el.addEventListener('pointercancel', up);
  el.addEventListener('keyup', () => el.classList.add('kb')); el.addEventListener('pointerdown', () => el.classList.remove('kb'));
  el.addEventListener('keydown', e => { const k={ArrowLeft:[-3,0,0],ArrowRight:[3,0,0],ArrowUp:[0,3,0],ArrowDown:[0,-3,0],PageUp:[0,0,3],PageDown:[0,0,-3]}[e.key]; if (!k) return; e.preventDefault(); const [a,b]=AX[S.cut], p=[...S.p], flip = S.cut===1 ? -S.side : S.cut===0 ? S.side : 1; p[a]+=k[0]*flip; p[b]+=k[1]; p[S.cut]+=k[2]; goTo(p); });
}
// ---------- updates ----------
const slicePos = () => S.p[S.cut];
// move the probe towards p, stopping at the edge of the brain
function goTo(p) {
  const from=S.p, mix=f => from.map((v,k) => v+(p[k]-v)*f); let f=1;
  if (inAt(...p)<.5) { let lo=0, hi=1; for (let k=0;k<12;k++) { const m=(lo+hi)/2; if (inAt(...mix(m))>=.5) lo=m; else hi=m; } f=lo; }
  const was=slicePos(); S.p=mix(f);
  if (S.dir==='f1' || S.dir==='f2' || (S.rel && slicePos()!==was)) map(); else { if (slicePos()!==was) slice(); probeUpdate(); controls(); }
}
function place(l) { S.e[S.slot]=l; S.slot=(S.slot+1)%4; fields(); }
function fields() { E1=pairField(S.e[0],S.e[1],S.i[0]); E2=pairField(S.e[2],S.e[3],S.i[1]); paintDots(); map(); }
function map() {
  if (S.auto) { S.min = 0; S.max = Math.max(.05, Math.round(.15*(S.i[0]+S.i[1])*20)/20); }   // 0.6 V/m at 4 mA in total
  V = new Float32Array(H.n); const u = S.dir==='best' ? null : fixedDir();
  for (let n=0,k=0;n<H.n;n++,k+=3) {
    const a=E1[k],b=E1[k+1],c=E1[k+2],d=E2[k],e=E2[k+1],f=E2[k+2];
    V[n] = S.view==='1' ? Math.hypot(a,b,c) : S.view==='2' ? Math.hypot(d,e,f) : !S.df ? 0 : u ? 2*Math.min(Math.abs(a*u[0]+b*u[1]+c*u[2]),Math.abs(d*u[0]+e*u[1]+f*u[2])) : tiMax(a,b,c,d,e,f);
  }
  relRange();
  const px=[0,0,0], C = pial.geometry.attributes.color, P = H.pialV;
  for (let k=0;k<P.length;k+=3) { shade(mapAt(P[k],P[k+1],P[k+2]),px,0); for (let c=0;c<3;c++) C.array[k+c]=(.25*205+.75*px[c])/255; }
  C.needsUpdate = true; slice(); probeUpdate(); controls();
}
// "Relative to peak" colours only what is within 20% of the peak of the visible map, and greys out the rest
const shown = () => { if (S.whole) return H.shell; const a=[]; for (let n=0;n<H.n;n++) if (Math.abs(H.xyz[n*3+S.cut]-S.p[S.cut])<=2.5) a.push(n); return a; };
let blob = null;
function relRange() {
  blob=null; const set=shown(); let top=0; for (const n of set) top=Math.max(top,V[n]); if (top<1e-6) return;
  if (S.rel) { S.max=top; S.min=.8*top; }
  const c=[0,0,0]; let k=0; for (const n of set) if (V[n]>=.8*top) { k++; for (let q=0;q<3;q++) c[q]+=H.xyz[n*3+q]; } blob={p:c.map(x=>x/k), top}; if (!S.whole) blob.p[S.cut]=S.p[S.cut];
}
function slice() {
  cap.visible = contour.visible = !S.whole; pial.material.clippingPlanes = S.whole ? [] : [clip]; hotspots();
  if (S.whole) { dirty = true; return; }
  const c=S.cut, [a,b]=AX[c], s=slicePos(), [a0,a1]=RANGE[a], [b0,b1]=RANGE[b], img=capCtx.createImageData(W,HH), p=[0,0,0]; p[c]=s;
  for (let j=0;j<HH;j++) for (let i=0;i<W;i++) { p[a]=a0+(i+.5)/W*(a1-a0); p[b]=b1-(j+.5)/HH*(b1-b0); const o=(j*W+i)*4; shade(mapAt(...p),img.data,o); img.data[o+3]=255*Math.max(0,Math.min(1,(inAt(...p)-.4)*5)); }
  capCtx.putImageData(img,0,0); capTex.needsUpdate = true;
  const P=cap.geometry.attributes.position; [[a0,b0],[a1,b0],[a1,b1],[a0,b1]].forEach((q,k) => { const v=[0,0,0]; v[a]=q[0]; v[b]=q[1]; v[c]=s; P.setXYZ(k,...v); }); P.needsUpdate = true; cap.geometry.computeBoundingSphere();
  const n=[0,0,0]; n[c]=-S.side; clip.normal.set(...n); clip.constant=S.side*s-.3;      // hide the brain on the open side of the slice
  const X=H.pialV, F=H.pialF, L=[], lift=.6;
  for (let t=0;t<F.length;t+=3) { const h=[0,1,2].map(k => X[F[t+k]*3+c]-s); if ((h[0]>0)===(h[1]>0) && (h[1]>0)===(h[2]>0)) continue;
    for (let k=0;k<3;k++) { const m=(k+1)%3; if ((h[k]>0)===(h[m]>0)) continue; const f=h[k]/(h[k]-h[m]), A=F[t+k]*3, B=F[t+m]*3; for (let q=0;q<3;q++) L.push(q===c ? s+lift*S.side : X[A+q]+f*(X[B+q]-X[A+q])); } }
  contour.geometry.dispose(); contour.geometry = new THREE.BufferGeometry(); contour.geometry.setAttribute('position', new THREE.Float32BufferAttribute(L,3)); dirty = true;
}
// Hotspots: local peaks of the TI map (highest within 14 mm, more than 27 mm apart), at least 60% of the strongest. On a slice, look in the slice; on the surface, in the outermost layer of the grid.
let spots = [];
const gridPos = n => H.xyz.subarray(n*3, n*3+3);
function outerLayer() {
  const [nx,ny,nz]=H.dim, at=(i,j,k) => i>=0&&j>=0&&k>=0&&i<nx&&j<ny&&k<nz && H.inside[(i*ny+j)*nz+k]; H.xyz=new Float32Array(H.n*3); H.shell=[];
  for (let i=0;i<nx;i++) for (let j=0;j<ny;j++) for (let k=0;k<nz;k++) { if (!at(i,j,k)) continue; const n=H.near[(i*ny+j)*nz+k]; H.xyz.set([H.origin[0]+5*i,H.origin[1]+5*j,H.origin[2]+5*k],n*3);
    if (!(at(i-1,j,k)&&at(i+1,j,k)&&at(i,j-1,k)&&at(i,j+1,k)&&at(i,j,k-1)&&at(i,j,k+1))) H.shell.push(n); }
}
function hotspots() {
  spots=[]; if (S.view!=='ti' || !S.spots || !S.df) return;
  const set=shown();
  let top=0; for (const n of set) top=Math.max(top,V[n]); if (top<1e-4) return;
  const c=set.filter(n => V[n]>=Math.max(.6*top,S.min)).sort((a,b) => V[b]-V[a]), d2=(a,b) => { const p=gridPos(a),q=gridPos(b); return (p[0]-q[0])**2+(p[1]-q[1])**2+(p[2]-q[2])**2; };
  for (let i=0;i<c.length && spots.length<6;i++) { let ok=true; for (let j=0;j<i && ok;j++) if (d2(c[i],c[j])<196) ok=false; if (ok && !spots.some(s => d2(c[i],s.n)<=729)) { const p=[...gridPos(c[i])]; if (!S.whole) p[S.cut]=S.p[S.cut]; spots.push({p, n:c[i], v:V[c[i]]}); } }
}
function orient(o,d) { o.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0), v3(unit(d))); }
let now = {a:0,b:0};
function probeUpdate() {
  const a=vecAt(E1,S.p), b=vecAt(E2,S.p), u = S.dir==='best' ? bestDir(a,b) : fixedDir();
  now = {a:dot(a,u), b:dot(b,u)}; const A=len(a), B=len(b), lo=Math.min(Math.abs(now.a),Math.abs(now.b)), hi=Math.max(Math.abs(now.a),Math.abs(now.b));
  const ang = A&&B ? Math.acos(Math.min(1,Math.abs(dot(a,b))/(A*B)))*180/Math.PI : NaN;
  probe.position.set(...S.p); stick.position.set(...S.p); stick.scale.set(1.1,64,1.1); orient(stick,u);
  const top = Math.max(A,B,1e-9); [a,b].forEach((f,k) => { const g=arrows[k], L=Math.max(9, 44*len(f)/top); g.visible = len(f)>1e-6; g.position.set(...S.p); orient(g,f); g.userData.a.scale.y=L-8; g.userData.a.position.y=(L-8)/2; g.userData.b.position.y=L-4; });
  const v=x => x.toFixed(2)+' V/m'; $('n1').textContent=v(A); $('n2').textContent=v(B); $('na').textContent = isNaN(ang) ? '–' : Math.round(ang)+'°'; $('nm').textContent=v(S.df?2*lo:0); $('nd').textContent = !S.df ? '0%' : hi>1e-9 ? Math.round(lo/hi*100)+'%' : '–';
  $('note').textContent = !S.df ? 'Both pairs run at the same frequency, so their fields simply add. Nothing beats, wherever you put the probe.' : A<1e-6 || B<1e-6 ? 'One pair is off, so there is only a plain carrier and no beating.' : S.dir==='best' ? 'The probe turns itself to wherever the beating is strongest. Pick a fixed direction to see what a neuron pointing that way would get.' : 2*lo < .3*tiMax(...a,...b) ? 'Hardly any beating along this direction, although there is some along others. Try "Strongest direction".' : 'The map and the waveforms now show the fields along this one direction.';
  dirty = true; scopes();
}
function scopes() {
  if (!H) return; const {a,b}=now, amp=Math.max(Math.abs(a)+Math.abs(b),1e-3), top=Math.max(amp,.1)*1.12, f1=S.fc, f2=S.fc+S.df, sg=Math.sign(a*b)||1;
  const prep = id => { const c=$(id), w=c.clientWidth, h=c.clientHeight, r=Math.min(devicePixelRatio,2); if (c.width!==Math.round(w*r)) { c.width=Math.round(w*r); } c.height=Math.round(h*r); const g=c.getContext('2d'); g.scale(r,r); g.font='13px Figtree,sans-serif'; g.fillStyle='#'+col.soft.getHexString(); return [g,w,h-22]; };
  const line=(g,w,f,c,lw) => { g.beginPath(); for (let x=0;x<=w;x+=.5) g.lineTo(x,f(x)); g.strokeStyle='#'+c.getHexString(); g.lineWidth=lw; g.stroke(); };
  const axis=(g,w,h,t) => { g.textAlign='left'; g.fillText('0',6,h+16); g.textAlign='right'; g.fillText(t,w-6,h+16); g.textAlign='left'; g.fillText('±'+amp.toFixed(2)+' V/m',6,15); };
  { const [g,w,h]=prep('s1'), y=v => h/2+6-v/top*(h/2-14); g.globalAlpha=1; const T=6/f1, p2=sg<0?Math.PI:0, t=x=>(x/w-.5)*T;
    line(g,w,x=>y(a*Math.cos(2*Math.PI*f1*t(x))),col.one,1.3); line(g,w,x=>y(b*Math.cos(2*Math.PI*f2*t(x)+p2)),col.two,1.3); line(g,w,x=>y(a*Math.cos(2*Math.PI*f1*t(x))+b*Math.cos(2*Math.PI*f2*t(x)+p2)),col.ink,2.2); { const l=T>=.001?(T*1e3).toFixed(1)+' ms':Math.round(T*1e6)+' µs'; axis(g,w,h,l); $('cap1').textContent=`Close-up: six carrier cycles (${l}) at the strongest moment`; }
    g.textAlign='right'; let x=w-6; for (const [s,c] of [['sum','ink'],['pair 2','two'],['pair 1','one']]) { g.fillStyle='#'+col[c].getHexString(); g.fillText(s,x,15); x-=g.measureText(s).width+10; } }
  { const [g,w,h]=prep('s2'), y=v => h/2+6-v/top*(h/2-14), T=S.df?2/S.df:.2, env=x=>S.df ? Math.sqrt(Math.max(0,a*a+b*b+2*Math.abs(a*b)*Math.cos(2*Math.PI*2*x/w-Math.PI))) : Math.abs(a)+Math.abs(b);
    // thousands of carrier cycles fit here, so they are drawn as the band that they fill
    g.beginPath(); for (let x=0;x<=w;x++) g.lineTo(x,y(env(x))); for (let x=w;x>=0;x--) g.lineTo(x,y(-env(x))); g.globalAlpha=.28; g.fillStyle='#'+col.ink.getHexString(); g.fill(); g.globalAlpha=1; g.fillStyle='#'+col.soft.getHexString();
    line(g,w,x=>y(env(x)),col.ink,2.4); line(g,w,x=>y(-env(x)),col.ink,1); axis(g,w,h,T>=1?T.toFixed(1)+' s':Math.round(T*1000)+' ms'); $('cap2').textContent=!S.df ? 'No beat: both pairs at the same frequency' : `Two beats at ${S.df} Hz: carrier (shaded) and its envelope (line)`; }
}
// each slider has a number box beside it for exact values
function num(id,v) { $(id).value=v; if (document.activeElement!==$(id+'n')) $(id+'n').value=v; }
function controls() {
  bars();
  for (let k=0;k<4;k++) { $('e'+k).value=S.e[k]; $('e'+k).classList.toggle('on',S.slot===k); }
  num('i1',S.i[0]); num('i2',S.i[1]); $('lock').checked=S.lock;
  num('fc',S.fc); num('df',S.df); num('min',+S.min.toFixed(2)); num('max',+S.max.toFixed(2)); $('barmin').textContent = S.rel ? '80%' : S.min>0 ? S.min.toFixed(2) : '0'; $('bargrey').hidden = !(S.min>0); $('bargrey').textContent = S.rel ? 'Grey: under 80% of the peak' : 'Grey: below the minimum'; $('spots').checked=S.spots; $('barmax').textContent = S.rel ? `Peak: ${S.max.toFixed(2)} V/m` : S.max.toFixed(2)+' V/m or more';
  $('scale').querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.v===(S.rel?'rel':S.auto?'auto':'own')));
  $('barname').textContent = S.view==='1' ? 'Field 1 strength' : S.view==='2' ? 'Field 2 strength' : S.dir==='best' ? 'TI modulation, strongest direction' : 'TI modulation along the probe';
  [['left','right'],['back','front'],['down','up']].forEach((w,k) => { const s=Math.round(S.p[k]); $('p'+k).value=s; $('p'+k+'v').textContent=Math.abs(s)+' mm '+(s<0?w[0]:w[1]); });
  for (const [id,v] of [['view',S.view],['cut',S.whole?'s':S.cut]]) $(id).querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.v==v));
  $('dirs').querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.d===S.dir)); $('angles').hidden = S.dir!=='own'; $('az').value=S.az; $('ti').value=S.ti; $('azv').textContent=S.az+'°'; $('tiv').textContent=S.ti+'°';
  $('presets').querySelectorAll('button').forEach((b,k) => { const p=PRESETS[k][1]; b.setAttribute('aria-pressed', p.e.join()===S.e.join() && p.i.join()===S.i.join()); });
}
function wire() {
  const paper=/^e\d$/, sorted=[...H.labels].sort((a,b)=>a.localeCompare(b,'en',{numeric:true})), group=(l,f)=>{ const g=document.createElement('optgroup'); g.label=l; g.append(...sorted.filter(f).map(n=>new Option(n,n))); return g; };
  for (let k=0;k<4;k++) { const s=$('e'+k); s.append(group('Hippocampus paper',n=>paper.test(n)),group('10-10 positions',n=>!paper.test(n))); s.addEventListener('focus',()=>{S.slot=k;controls();}); s.addEventListener('change',()=>{S.e[k]=s.value;fields();}); }
  const R = v => Math.round(v*10)/10;
  const cur=(k,v)=>{ const tot=S.i[0]+S.i[1]; if (S.lock) { v=Math.max(tot-10, Math.min(tot,v)); S.i[1-k]=R(tot-v); } S.i[k]=R(v); fields(); };
  const both=(id,f)=>{ const a=$(id), b=$(id+'n'), go=el=>{ if (el.value==='' || isNaN(el.value)) return; f(Math.max(+a.min,Math.min(+a.max,+el.value))); }; a.addEventListener('input',()=>go(a)); b.addEventListener('input',()=>go(b)); b.addEventListener('blur',controls); };
  both('i1',v=>cur(0,v)); both('i2',v=>cur(1,v)); $('lock').addEventListener('change',e=>{S.lock=e.target.checked;});
  both('fc',v=>{S.fc=Math.round(v);controls();scopes();}); both('df',v=>{ const z=!S.df!==!v; S.df=v; if (z) map(); else { controls(); scopes(); } });
  $('spots').addEventListener('change',e=>{S.spots=e.target.checked;hotspots();dirty=true;});
  $('scale').addEventListener('click',e=>{ const b=e.target.closest('button'); if (!b) return; S.rel=b.dataset.v==='rel'; S.auto=b.dataset.v==='auto'; if (b.dataset.v==='own') { S.min=Math.round(S.min*20)/20; S.max=Math.max(S.min+.05,Math.round(S.max*20)/20); } map(); });
const c2 = v => Math.round(v*100)/100;
  both('max',v=>{ S.auto=S.rel=false; S.max=Math.max(.05,c2(v)); if (S.min>S.max-.05) S.min=c2(Math.max(0,S.max-.05)); map(); });
  both('min',v=>{ S.auto=S.rel=false; S.min=c2(v); if (S.max<S.min+.05) S.max=c2(S.min+.05); map(); });
  for (let c=0;c<3;c++) $('p'+c).addEventListener('input',e=>{ const p=[...S.p]; p[c]=+e.target.value; goTo(p); });
  $('view').addEventListener('click',e=>{const b=e.target.closest('button');if(b){S.view=b.dataset.v;map();}});
  $('cut').addEventListener('click',e=>{const b=e.target.closest('button');if(b){S.whole=b.dataset.v==='s'; if(!S.whole)S.cut=+b.dataset.v; look();map();}});
  $('dirs').addEventListener('click',e=>{const b=e.target.closest('button');if(b){S.dir=b.dataset.d;map();}});
  for (const k of ['az','ti']) $(k).addEventListener('input',e=>{S[k]=+e.target.value;map();});
  ['learn','learn2','learn3'].forEach((id,c)=>$(id).addEventListener('click',()=>{S.course=c;teach(0);$('lesson').scrollIntoView({block:'start'});})); $('next').addEventListener('click',()=>S.lesson===COURSES[S.course].length-1?stop():teach(S.lesson+1)); $('back').addEventListener('click',()=>teach(S.lesson-1)); $('quit').addEventListener('click',stop);
  PRESETS.forEach(([n,p]) => { const b=document.createElement('button'); b.textContent=n; b.addEventListener('click',()=>{ if (S.lesson>=0) stop(); const turn=S.cut!==p.cut||S.side<0||S.whole!==!!p.whole; Object.assign(S,{whole:false},JSON.parse(JSON.stringify(p)),{view:'ti',slot:0}); if(turn)look(); fields(); }); $('presets').append(b); });
  new ResizeObserver(scopes).observe($('s2'));
}
// ---------- lesson ----------
const HEAD={e:['T7','T8','Fpz','Oz'],i:[2,2],whole:false,cut:2,p:[0,-20,8],max:.75}, HAND={i:[2,2],whole:true,p:[-55,-25,60]}, n2 = x => x.toFixed(2);
const tiAt = p => { const a=vecAt(E1,p), b=vecAt(E2,p); return tiMax(...a,...b); };
const angAt = p => { const a=vecAt(E1,p), b=vecAt(E2,p); return Math.round(Math.acos(Math.min(1,Math.abs(dot(a,b))/(len(a)*len(b))))*180/Math.PI); };
const words=['no','one','two','three','four','five','six'];
const tiOf = (e,i,p) => tiMax(...vecAt(pairField(e[0],e[1],i[0]),p), ...vecAt(pairField(e[2],e[3],i[1]),p));
const cm = (p,q) => Math.round(len(p.map((x,k)=>x-q[k]))/10);
const HIP = [['Front',[-25,-12,-22]],['Middle',[-29,-23,-15]],['Back',[-26,-34,-6]]];     // rough points along the left hippocampus
const hipTi = (i=S.i) => HIP.map(([,p]) => { const a=vecAt(E1,p), b=vecAt(E2,p), f=i[0]/(S.i[0]||1), g=i[1]/(S.i[1]||1); return tiMax(...a.map(x=>x*f),...b.map(x=>x*g)); });
const DEEP={e:['e1','e2','e3','e4'], whole:false, cut:2, p:[-28,-23,-16], max:1.25, view:'ti', hip:true};
const CROSSED = [
  ['The tempting idea', {...HEAD, view:'1'}, () => `Pair 1 runs from side to side, T7 to T8. Pair 2 runs front to back, Fpz to Oz. They cross in the middle of the head, where the probe is, so surely the TI is strongest there? This is field 1. Try the Field 2 button as well.`],
  ['What you get', {...HEAD, view:'ti'}, () => `The envelope peaks in ${words[spots.length]} places, and none of them is the middle. At the crossing it is ${n2(tiAt(S.p))} V/m. The strongest hotspot reaches ${n2(spots[0].v)} V/m, out towards the edge of the brain.`],
  ['Why the middle loses out', {...HEAD, view:'ti'}, () => `TI is strongest where both fields are strong and push along the same line. At the crossing they are ${angAt(S.p)}° apart, about the worst angle possible. Out at the strongest hotspot the fields have curved towards each other and are only ${angAt(spots[0].p)}° apart. Each field is also stronger nearer its own electrodes.`],
  ['It is worse in a single direction', {...HEAD, view:'ti', dir:'y'}, () => `So far the map has shown the best direction at every point. Now it shows only front to back, as if that is the way your target neurons point. The dark cross is where there is no beating: ${n2(2*Math.min(Math.abs(now.a),Math.abs(now.b)))} V/m at the crossing. "Left to right" looks much the same. Only the diagonals survive in the middle.`],
  ['The same thing over motor cortex', {...HAND, e:['C1','C5','F3','P3'], max:1.1, view:'ti'}, () => `Here C1 to C5 crosses F3 to P3, with the probe under C3 as the target. The effect is milder this close to the electrodes, but the target still misses out: ${n2(tiAt(S.p))} V/m, against ${n2(spots[0].v)} V/m at a hotspot ${Math.round(len(S.p.map((x,k)=>x-spots[0].p[k]))/10)} cm away.`],
  ['Line the pairs up instead', {...HAND, e:['FC1','FC5','CP1','P5'], max:1.1, view:'ti'}, () => `With the pairs side by side, FC1 to FC5 and CP1 to P5, the strongest hotspot is ${cm(spots[0].p,S.p)<1?'right on the target':'close to the target'}. Under C3 the envelope is ${n2(tiAt(S.p))} V/m, a little less than the ${n2(tiOf(['C1','C5','F3','P3'],S.i,S.p))} V/m the cross gave. The difference is that ${tiAt(S.p)>.97*spots[0].v?'nowhere else in the brain beats the target any more':'the target is now close to being the strongest place'}.`],
];
const BAND={e:['F9','F10','P9','P10'], whole:false, cut:2, p:[0,-15,30], view:'ti', rel:true, spots:false};
const STEER = [
  ['Start balanced', {...BAND, i:[2,2], prof:'ti'}, () => `Two pairs run from side to side: F9 to F10 at the front and P9 to P10 at the back, with 2 mA each. The map shows only the places within 20% of the peak, which we will call the hot zone. The ring marks its centre. With equal currents it lies across the middle of the head.`],
  ['Turn the front pair down', {...BAND, i:[1,3], prof:'ti'}, () => `The front pair now has 1 mA and the back pair 3 mA. The total is still 4 mA and no electrode has moved, but the centre of the hot zone has slid ${cm(blob.p,S.from)} cm forwards, towards the weaker pair.`],
  ['Why towards the weaker pair?', {...BAND, i:[1,3], prof:'fields'}, () => `Each field fades with distance from its own pair. Where they line up, the beating is twice the weaker one, so the peak sits where the two curves cross. With less current in the front pair, its curve drops and the crossing point moves towards it.`],
  ['Steer the other way', {...BAND, i:[3,1], prof:'ti'}, () => `Swap the currents, 3 mA in front and 1 mA behind, and it slides ${cm(blob.p,S.from)} cm backwards instead.`],
  ['What steering costs', {...BAND, i:[1,3], prof:'both'}, () => `This time the graph shows real strength instead of a share of the peak. With equal currents the peak in this slice is ${n2(S.top0)} V/m. Steered forwards it is ${n2(blob.top)} V/m. With the same total current, moving the TI also makes it a little weaker.`],
  ['In real use: the hippocampus', {...DEEP, i:[1,3], max:.8}, () => `Violante and colleagues steered TI along the left hippocampus in people in 2023, using this 1 to 3 ratio. The hot zone in this slice moves ${cm(blob.p,S.from)} cm forwards. The hippocampus is deep and only about 4 cm long, so along it the change is a gentle tilt towards the front. This simple head also shows more TI in the cortex than their detailed model did.`],
  ['Your turn', {...BAND, i:[2,2], lock:true, prof:'ti'}, () => `The total is locked at 4 mA, so moving one current slider moves the other. Slide between the ends and watch the hot zone travel. Unequal currents are a tool here, not a mistake.`],
];
// how far apart the pairs sit: the same two target points, with the pairs moved outwards
const NEAR=['FC1','FC5','CP1','P5'], MID=['F1','F5','P1','P5'], FAR=['AF3','AF7','PO3','PO7'], DNEAR=['FT7','FT8','TP7','TP8'], DFAR=['F7','F8','P7','P8'];
const spot = n => H.el[H.labels.indexOf(n)];
const gap = e => { const q=e.map(spot); return Math.round(len([0,1,2].map(k => (q[0][k]+q[1][k]-q[2][k]-q[3][k])/2))/10); };
// size of the hot zone (within 20% of the peak) in the whole brain, in cubic cm: each grid point stands for 5 x 5 x 5 mm
const hotSize = () => { const top=V.reduce((a,b)=>Math.max(a,b),0); return Math.round(V.reduce((k,v)=>k+(v>=.8*top),0)*.125); };
const hotSizeOf = e => { const was=S.e; S.e=e; fields(); const v=hotSize(); S.e=was; fields(); return v; };
const topOf = e => { const was=S.e; S.e=e; fields(); const v=blob.top; S.e=was; fields(); return v; };
const row = (e,p) => [`${gap(e)} cm`, tiOf(e,[2,2],p), e.join()===S.e.join()];
const TOP={...HAND, view:'ti', max:.8, chart:[NEAR,MID,FAR]};
const APART = [
  ['Pairs close together', {...TOP, e:NEAR}, () => `The target is motor cortex under C3, where the probe is. One pair sits just in front of it and the other just behind, ${gap(S.e)} cm apart, with 2 mA each. Both fields are strong at the target, and the TI there is ${n2(tiAt(S.p))} V/m.`],
  ['Move them apart', {...TOP, e:MID}, () => `Now the pairs are ${gap(S.e)} cm apart, with the same currents. Each field fades quickly with distance from its own pair, and the target is now far from both. The TI there drops to ${n2(tiAt(S.p))} V/m.`],
  ['Further still', {...TOP, e:FAR}, () => `At ${gap(S.e)} cm, the target gets only ${n2(tiAt(S.p))} V/m, about ${Math.round(tiOf(NEAR,S.i,S.p)/tiAt(S.p))} times less than at the start. The strongest hotspot is no longer on the target either. It is ${cm(spots[0].p,S.p)} cm away.`],
  ['Where did the current go?', {...HAND, e:FAR, view:'1', max:1.2}, () => `It is still there. This is field 1 alone, with the pairs still ${gap(S.e)} cm apart. Under its own electrodes it reaches ${n2(blob.top)} V/m, but field 2 hardly reaches that far, so there is almost nothing for it to beat with. That tissue gets a strong, nearly steady carrier instead of TI.`],
  ['The TI spreads out too', {...TOP, e:FAR, whole:false, cut:2, p:[-45,-20,5], rel:true, spots:false, chart:null}, () => `Here is the TI again in a slice lower down, where it is now strongest, showing only the places within 20% of its peak. Across the whole brain, that zone is now about ${hotSize()} cm³, against ${hotSizeOf(NEAR)} cm³ with the pairs close together. So the TI is weaker and less focused.`],
  ['Deep targets are different', {...DEEP, hip:false, e:DFAR, p:[0,-20,8], max:.8, chart:[DNEAR,DFAR]}, () => `For a target in the middle of the head, some distance can help. Moving the pairs from ${gap(DNEAR)} to ${gap(DFAR)} cm apart lowers the TI at the centre a little, from ${n2(tiOf(DNEAR,S.i,S.p))} to ${n2(tiAt(S.p))} V/m. But it halves the strongest TI in this slice, out at the edge of the brain, from ${n2(topOf(DNEAR))} to ${n2(blob.top)} V/m. So there is no single right distance: it depends on how deep the target is.`],
];
// graph along the midline of the slice, from back to front
const LINE = Array.from({length:88},(_,k)=>-105+k*2);
function graph() {
  const on=S.lesson>=0 && S.prof; $('lprof').hidden=!on; if (!on) return;
  const line=LINE.filter(y=>inAt(0,y,S.p[2])>.5), g1=pairField(S.e[0],S.e[1],2), g2=pairField(S.e[2],S.e[3],2), pts=line.map(y => { const p=[0,y,S.p[2]]; return [vecAt(E1,p),vecAt(E2,p),vecAt(g1,p),vecAt(g2,p)]; });
  const now=pts.map(q=>tiMax(...q[0],...q[1])), eq=pts.map(q=>tiMax(...q[2],...q[3])), rel=a=>{ const m=Math.max(...a,1e-9); return a.map(x=>x/m); };
  const f=S.prof==='fields', c = f ? [[pts.map(q=>len(q[0])),'#5cb8ee','Front pair'],[pts.map(q=>len(q[1])),'#ff9550','Back pair']] : [[S.prof==='ti'?rel(eq):eq,'#9a94ad','Equal currents'],[S.prof==='ti'?rel(now):now,'#5ec962','Now']];
  const top=Math.max(...c.flatMap(x=>x[0])), X=k=>k/(line.length-1)*500, Y=v=>104-Math.min(v/top,1.05)*88;
  const path=a=>a.map((v,k)=>(k?'L':'M')+X(k).toFixed(1)+' '+Y(v).toFixed(1)).join('');
  let extra=''; if (f) { const m=pts.map((q,k)=>Math.min(c[0][0][k],c[1][0][k])), b=m.indexOf(Math.max(...m)); extra=`<path d="${path(m)}L500 104L0 104Z" fill="#5ec962" opacity=".45"/><circle cx="${X(b)}" cy="${Y(m[b])}" r="6" fill="#fff" stroke="#1d1930" stroke-width="2"/>`; }
  $('lprof').innerHTML=`<div>${c.map(x=>`<span style="--k:${x[1]}">${x[2]}</span>`).join('')}${f?'<span style="--k:#5ec962">Weaker of the two</span>':''}</div><svg viewBox="0 0 500 108" preserveAspectRatio="none" role="img" aria-label="Graph along the midline from back to front">${extra}${c.map(x=>`<path d="${path(x[0])}" fill="none" stroke="${x[1]}" stroke-width="3" vector-effect="non-scaling-stroke"/>`).join('')}</svg><div><b>Back of head</b><b>${f?'Field strength':S.prof==='ti'?'TI, share of peak':'TI strength'}</b><b>Front of head</b></div>`;
}
const COURSES = [CROSSED, STEER, APART];
function bars() {
  graph(); const on=S.lesson>=0 && (S.hip || S.chart); $('lbars').hidden=!on; if (!on) return;
  const tis=hipTi(), best=Math.max(...tis), rows = S.hip ? HIP.map(([n],k)=>[n,tis[k],tis[k]===best]) : S.chart.map(e=>row(e,S.p)), full = S.hip ? .7 : Math.max(...rows.map(x=>x[1]));
  $('lbars').innerHTML=(S.hip?'':'<p>TI at the probe, by distance between the pairs</p>')+rows.map(([n,v,top])=>`<div${top?' class="top"':''}><span>${n}</span><i><b style="width:${Math.min(100,v/full*100)}%"></b></i><span>${n2(v)} V/m</span></div>`).join('');
}
function teach(k) {
  const LESSON=COURSES[S.course], [title,set,text]=LESSON[k], was=S.lesson<0?'':S.whole+'/'+S.cut; Object.assign(S,{dir:'best',spots:true,auto:false,min:0,hip:false,rel:false,prof:'',chart:null,from:null,df:S.df||10,lock:false,slot:0},JSON.parse(JSON.stringify(set)),{lesson:k});
  if (was!==S.whole+'/'+S.cut) look(); if (S.course===1) { const i=S.i; S.i=[2,2]; fields(); S.from=blob.p; S.top0=blob.top; S.i=i; } fields(); $('lesson').hidden=false; $('ltitle').textContent=title; $('ltext').textContent=text(); $('lstep').textContent=`Step ${k+1} of ${LESSON.length}`; $('back').disabled=k===0; $('next').textContent=k===LESSON.length-1?'Finish':'Next'; bars();
}
function stop() { S.lesson=-1; S.hip=S.rel=false; S.spots=true; S.from=null; S.prof=''; S.chart=null; S.lock=false; S.auto=true; $('lesson').hidden=true; map(); }
async function start(saved) {
  try { H = await load(); } catch (e) { $('load').textContent='The head model did not load. Check your connection and reload the page.'; return; }
  if (saved && saved.e) Object.assign(S,saved);
  try { theme0(); build(); } catch (e) { console.error(e); $('load').textContent='This page needs WebGL, which this browser has turned off or does not support.'; return; }
  outerLayer(); wire(); $('lesson').hidden=S.lesson<0; if (S.lesson>=0) teach(S.lesson); else fields(); $('load').remove();
}
function theme0() { for (const k of ['one','two','ink','soft']) col[k]=css('--'+k); }
window.TI = {S, get now(){return now;}, tiMax, bestDir, get spots(){return spots;}, get blob(){return blob;}, vec:(p)=>[vecAt(E1,p),vecAt(E2,p)], set:o=>{Object.assign(S,o);fields();}, look};   // for checks
window.claude?.hot?.snapshot?.(() => S);
window.claude?.hot?.ready ? window.claude.hot.ready(start) : start(window.claude?.hot?.data);
}
