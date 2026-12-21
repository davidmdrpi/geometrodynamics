"""Build an animated status page for the two-mouth boomerang cycle.

The page replays the archived effective-model cycle
(runs/20261202_two_mouth_boomerang) and the level-one throat waist
histories (runs/20261219_nonlinear_waist). Every plotted value is read
from those archives. Each event is tagged by what supports it: computed
kinematics, an assumed interaction rule, or a step that the later
geometric studies (#402-#413) tested without deriving.

    python -m experiments.closure_ledger.antipodal_network.animate_boomerang
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
RUNS = ROOT / "experiments" / "closure_ledger" / "runs"
CYCLE = RUNS / "20261202_two_mouth_boomerang"
WAIST = RUNS / "20261219_nonlinear_waist"
OUT = ROOT / "docs" / "boomerang_animation.html"

STATUS = {
    "split": "assumed",
    "A emits": "tested",
    "B reflects": "computed",
    "A catches": "tested",
    "B emits": "tested",
    "A reflects": "computed",
    "B catches": "assumed",
}


def vertices() -> list[dict]:
    with open(CYCLE / "vertices.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        out.append(
            {
                "name": r["vertex"],
                "eta": float(r["eta"]),
                "a": float(r["a"]),
                "chiA": float(r["chi_A"]),
                "chiB": float(r["chi_B"]),
                "pA": float(r["p_A"]),
                "pB": float(r["p_B"]),
                "k": float(r["k"]),
                "mA": float(r["m_A"]),
                "mB": float(r["m_B"]),
                "status": STATUS[r["vertex"]],
            }
        )
    return out


def trajectory(events: list[dict]) -> list[list[float]]:
    with open(CYCLE / "trajectory.csv", newline="") as f:
        rows = [
            (float(r["eta"]), float(r["chi_a"]), float(r["chi_b"]))
            for r in csv.DictReader(f)
        ]
    rows += [(e["eta"], e["chiA"], e["chiB"]) for e in events]
    rows.sort()
    return [[round(x, 7) for x in r] for r in rows]


def packet(events: list[dict], d: float) -> list[list[float]]:
    """Breakpoints (eta, y) of the packet on the auxiliary arm.

    The first excursion uses y_A = chi_A, y_B = chi_B + d; the conjugate
    arm exchanges A and B. The packet moves at unit conformal speed.
    """
    e = {v["name"]: v for v in events}
    e0, e2, e3 = e["A emits"]["eta"], e["B reflects"]["eta"], e["A catches"]["eta"]
    e4, e5, e6 = e["B emits"]["eta"], e["A reflects"]["eta"], e["B catches"]["eta"]
    y0 = e["A emits"]["chiA"]
    y2 = y0 + (e2 - e0)
    y3 = y2 - (e3 - e2)
    y4 = e["B emits"]["chiB"]
    y5 = y4 + (e5 - e4)
    y6 = y5 - (e6 - e5)
    return [[e0, y0], [e2, y2], [e3, y3], [e4, y4], [e5, y5], [e6, y6]]


def port_error(events: list[dict], pk: list[list[float]], d: float) -> float:
    """Largest angular miss between the packet and the port it should meet."""
    e = {v["name"]: v for v in events}

    def wrap(x: float) -> float:
        return (x + math.pi) % (2 * math.pi) - math.pi

    checks = [
        (pk[1][1], e["B reflects"]["chiB"] + d),
        (pk[2][1], e["A catches"]["chiA"]),
        (pk[4][1], e["A reflects"]["chiA"] + d),
        (pk[5][1], e["B catches"]["chiB"]),
    ]
    return max(abs(wrap(a - b)) for a, b in checks)


def waist(name: str) -> list[list[float]]:
    rows = []
    with open(WAIST / name) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            t, w = line.split(",")[:2]
            rows.append([round(float(t), 3), round(float(w), 7)])
    return rows


def data() -> dict:
    result = json.loads((CYCLE / "result.json").read_text())["primary"]
    d = float(result["d"])
    ev = vertices()
    pk = packet(ev, d)
    rest = json.loads((WAIST / "response.json").read_text())["rest"]
    return {
        "d": d,
        "K": float(result["K"]),
        "maxSpeed": float(result["max_mouth_speed"]),
        "split": float(result["launch"][0]),
        "maxKick": max(abs(x) for pair in result["impulses"] for x in pair),
        "events": ev,
        "path": trajectory(ev),
        "packet": pk,
        "portError": port_error(ev, pk, d),
        "rest": rest,
        "N": waist("N_1.csv"),
        "D": waist("D_1.csv"),
    }


def build() -> str:
    payload = json.dumps(data(), separators=(",", ":"))
    return TEMPLATE.replace("__DATA__", payload)


TEMPLATE = r"""<title>Boomerang cycle status</title>
<meta name="claude:search" content="An animated replay of the two-mouth boomerang cycle in a closed expanding and contracting universe, built from the archived run. Two wormhole mouths split, trade light pulses along a shortcut arm, store energy across turnaround and reunite at the antipode. Each event is marked as computed, assumed, or tested without being derived, and a second panel replays the driven throat squeezing and rebounding.">
<meta name="claude:viewport-fit-sides" content="cover">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Red+Hat+Display:wght@600;700&family=Red+Hat+Text:wght@400;500;600&display=swap" rel="stylesheet">
<style>
:root{color-scheme:light dark;
--band:light-dark(#0b1f4b,#070f26);--bandink:#fff;--bandsoft:light-dark(#b9c6e6,#9fb0d8);
--bg:light-dark(#eef1f7,#0c1430);--panel:light-dark(#fff,#111c3d);--ink:light-dark(#0b1f4b,#e8ecf7);--soft:light-dark(#4a5878,#a3afcc);
--line:light-dark(#d6dcea,#26335a);--accent:#e0115f;--comp:light-dark(#0b1f4b,#8fb0ff);--assume:light-dark(#8a94ab,#7d89a6);
--ring:light-dark(#0b1f4b,#8fb0ff);--arm:light-dark(#c4cbe0,#3a4a78)}
:root[data-theme=light]{color-scheme:light}:root[data-theme=dark]{color-scheme:dark}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 "Red Hat Text",system-ui,sans-serif;overflow-x:clip}
h1,h2,h3{font-family:"Red Hat Display",system-ui,sans-serif;line-height:1.08;margin:0}
.pad{padding-left:max(5vw,16px,env(safe-area-inset-left,0px));padding-right:max(5vw,16px,env(safe-area-inset-right,0px))}
.wrap{max-width:1240px;margin:0 auto}
header{background:var(--band);color:var(--bandink);margin-top:calc(-1*env(safe-area-inset-top,0px));padding-top:calc(env(safe-area-inset-top,0px) + 2.4rem);padding-bottom:2rem}
header h1{font-size:clamp(30px,4.4vw,50px);max-width:20ch}
header p{color:var(--bandsoft);max-width:66ch;margin:.8rem 0 0;font-size:17px}
.stage{display:grid;grid-template-columns:minmax(0,1.35fr) minmax(0,1fr);gap:20px;margin-top:-1px;padding-block:24px}
.card{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:18px}
#sky{width:100%;height:auto;display:block;aspect-ratio:1/1;max-height:640px}
.ctl{display:flex;flex-wrap:wrap;gap:10px;align-items:center;margin-top:10px}
button{font:600 15px "Red Hat Text",system-ui,sans-serif;min-height:44px;padding:0 16px;border-radius:10px;border:1px solid var(--line);background:var(--panel);color:var(--ink);cursor:pointer}
button.main{background:var(--band);color:#fff;border-color:var(--band)}
button:focus-visible,input:focus-visible{outline:3px solid var(--accent);outline-offset:2px}
input[type=range]{flex:1 1 200px;accent-color:var(--accent);min-height:44px}
.readout{font:600 15px "Red Hat Text",system-ui,sans-serif;color:var(--soft)}
.tl{position:relative;height:46px;margin:6px 6px 0}
.tl .bar{position:absolute;left:0;right:0;top:20px;height:4px;border-radius:2px;background:var(--line)}
.tl .store{position:absolute;top:20px;height:4px;background:var(--accent);opacity:.35}
.tl .dot{position:absolute;top:13px;width:18px;height:18px;margin-left:-9px;border-radius:50%;border:3px solid var(--panel);padding:0;min-height:0}
.tl .now{position:absolute;top:6px;width:2px;height:34px;background:var(--ink);margin-left:-1px}
.chip{display:inline-block;font:600 13px "Red Hat Text",sans-serif;padding:2px 10px;border-radius:99px;border:1.5px solid currentColor}
.c-computed{color:var(--comp)}.c-assumed{color:var(--assume)}.c-tested{color:var(--accent)}
#ev h3{font-size:24px;margin:.5rem 0 .2rem}
#ev .meta{color:var(--soft);font-size:15px}
#ev p{margin:.7rem 0 0}
#ev .found{border-left:4px solid var(--accent);padding:.2rem 0 .2rem .8rem;margin-top:.9rem}
#ev .found b{color:var(--accent)}
.side{display:grid;gap:20px;align-content:start}.kf{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:14px}.kf div{font-size:14px;color:var(--soft)}.kf b{display:block;font:700 24px "Red Hat Display",sans-serif;color:var(--ink)}.kf b.x{color:var(--accent)}
.legend{display:flex;flex-wrap:wrap;gap:8px 14px;margin-top:14px;font-size:14px;color:var(--soft)}
section{padding-block:clamp(24px,4vw,48px)}
section h2{font-size:clamp(24px,3vw,34px);max-width:30ch}
section .lead{color:var(--soft);max-width:70ch;margin:.6rem 0 1.2rem}
.steps{display:grid;gap:10px}
.step{display:grid;grid-template-columns:7.2em minmax(0,1fr) auto;gap:14px;align-items:start;background:var(--panel);border:1px solid var(--line);border-radius:12px;padding:12px 14px;cursor:pointer;text-align:left;font:inherit;color:inherit;min-height:44px}
.step:hover{border-color:var(--ink)}
.step .eta{font-weight:600;color:var(--soft)}
.step b{font-family:"Red Hat Display",sans-serif}
.throat{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:20px}
.neck svg{width:100%;height:auto;display:block}
.facts{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;margin-top:18px}
.fact{background:var(--panel);border:1px solid var(--line);border-radius:12px;padding:14px}
.fact .n{font:700 30px "Red Hat Display",sans-serif;color:var(--accent);line-height:1.1}
.fact .n.k{color:var(--ink)}
footer{color:var(--soft);font-size:14px;padding-block:24px 40px;border-top:1px solid var(--line)}
footer code{font-size:13px}
@media(max-width:860px){.stage,.throat{grid-template-columns:minmax(0,1fr)}.step{grid-template-columns:5.2em minmax(0,1fr)}.step .chip{grid-column:2;justify-self:start}}
@media(prefers-reduced-motion:reduce){*{transition:none!important}}
</style>

<header class="pad"><div class="wrap">
<h1>The boomerang closes only with its storage and release assumed</h1>
<p>Two wormhole mouths split in a closed universe, swap light pulses along a shortcut arm and reunite at the antipode. The run below replays the archived effective-model cycle. The later geometric studies tried to derive its storage, conversion and release steps from the throat itself, and have not.</p>
</div></header>

<div class="pad"><div class="wrap stage">
<div class="card">
<svg id="sky" viewBox="-300 -300 600 600" role="img" aria-label="Exterior great circle with both mouths, the optical arm and the packet"></svg>
<div class="tl" id="tl"><div class="bar"></div></div>
<div class="ctl">
<button class="main" id="play" type="button">Pause</button>
<input id="scrub" type="range" min="0" max="1000" value="0" aria-label="Conformal time">
<span class="readout" id="clock"></span>
</div>
<div class="legend">
<span><span class="chip c-computed">Computed</span> local kinematics</span>
<span><span class="chip c-assumed">Assumed</span> ideal interaction rule</span>
<span><span class="chip c-tested">Tested, not derived</span> geometry did not supply it</span>
</div>
</div>
<div class="side">
<div class="card" id="ev" aria-live="polite"></div>
<div class="card kf" id="kf"></div>
</div>
</div></div>

<section class="pad"><div class="wrap">
<h2>Each step, and what supports it</h2>
<p class="lead">Only the two reflections are pure kinematics. The split and reunion are ideal vertices. The emission, catch and release need a converter and a receiver that the later studies tried to build out of the handle and throat geometry.</p>
<div class="steps" id="steps"></div>
</div></section>

<section class="pad" style="background:var(--panel)"><div class="wrap">
<h2>The driven throat squeezes, then rebounds</h2>
<p class="lead">Separate supported-throat model, on its own clock. A four-cycle level-one pulse at the rim (amplitude 0.745 with a free scalar at the waist, 0.780 with it fixed). Waist radius is plotted from the archive; the hourglass outline is schematic and its narrowing is drawn five times larger.</p>
<div class="throat">
<div class="neck card"><svg id="nN" viewBox="0 0 400 380" role="img" aria-label="Free scalar waist"></svg></div>
<div class="neck card"><svg id="nD" viewBox="0 0 400 380" role="img" aria-label="Fixed scalar waist"></svg></div>
</div>
<div class="ctl"><button id="tplay" type="button">Pause throat</button><input id="tscrub" type="range" min="0" max="500" value="0" aria-label="Throat time"><span class="readout" id="tclock"></span></div>
<div class="facts">
<div class="fact"><div class="n k" id="fN"></div>deepest squeeze, free waist (N)</div>
<div class="fact"><div class="n k" id="fD"></div>deepest squeeze, fixed waist (D)</div>
<div class="fact"><div class="n">≈10% / 20%</div>of delivered work gathers near one node, N / D (#411, #412)</div>
<div class="fact"><div class="n k">No pinch-off</div>at any tested resolution; only the square-root law stays causal (#410)</div>
</div>
<p class="lead" style="margin-top:1.2rem">Tighter time control makes these trajectories converge through t = 8 on 64 and 128 panels and through t = 25 on 64 (#413). The throat is held at its rims here, so its radial impulse is not a mouth recoil and cannot be dropped into the cycle above.</p>
</div></section>

<footer class="pad"><div class="wrap">
Effective optical model: the arms are auxiliary circles with free null propagation; no Einstein equation was solved for them. Sources: <code>runs/20261202_two_mouth_boomerang</code> (vertices, trajectory, result) and <code>runs/20261219_nonlinear_waist</code> (N_1, D_1). Findings from docs/phase_matched_aperture.md, rim_force.md, launch_phase.md, passive_converter.md, source_only.md, converter_resonance.md, throat_inertia.md, stress_limit.md, canonical_neck.md, log_neck.md and temporal_neck.md. Built by <code>animate_boomerang.py</code>.
</div></footer>

<script>
{
const DATA=__DATA__;
const TXT={
"split":{t:"Parent splits",d:"A parent at rest splits into two counter-moving mouths. Most of the separation speed comes from this split, not from any optical kick: the largest optical impulse is 1.65% of the split momentum.",f:""},
"A emits":{t:"A emits on expansion",d:"A drops to a lower mass level and sends a pulse down the shortcut arm. The internal transition and its unit efficiency are inputs.",f:"<b>#408.</b> Every pre-registered converter test failed. The only source-only history needs the resonance set to 4.002632 times the carrier, about 1.3×10⁻⁶ above the fold where solutions vanish. The handle rim gives the wrong sign or a slope at least 12.83 times too steep; matching it would need about 99.5% of the load as extra inertia. Throat inertia puts the first pole at 7.70, not 4.00."},
"B reflects":{t:"B reflects the pulse",d:"Elastic reflection off the receding mouth, solved from local collision kinematics. B's kick is the largest optical impulse in the cycle.",f:""},
"A catches":{t:"A catches and stores",d:"A absorbs the returning pulse into an upper mass level and carries it across turnaround. No exterior photon survives the interval.",f:"<b>#402, #406.</b> No aperture shape reached 90% storage with both impulses within 5%. With the physical rim force, B's recoil reaches only 82.44% of target at speed 0.802. With physical forces at every contact, storage fails at every launch phase tested, and the converter turns unstable above a mouth speed of about 0.907."},
"B emits":{t:"B releases at resonance",d:"On contraction, B's allowed emission momentum falls to the fixed comoving mode K and B releases its stored level. The resonance and the stored level are inputs.",f:"<b>Same open converter.</b> The release needs the reciprocal resonance that #408 could not derive, and the stored level that #402 and #406 could not hold with physical forces. Detuning K by 2% leaves the pulse unfinished at reunion."},
"A reflects":{t:"A reflects the pulse",d:"The J-image of B's reflection: same signed impulse, computed from the same local kinematics.",f:""},
"B catches":{t:"Reunion at the antipode",d:"B catches the last pulse as the mouths meet and fuse into a rest parent of the original mass. Catch and reunion agree to 3.6×10⁻¹² in conformal time.",f:""}
};
const KF=[["Peak mouth speed",DATA.maxSpeed.toFixed(3)+" c",""],["Largest optical kick",(100*DATA.maxKick/DATA.split).toFixed(2)+"% of split",""],["Packet meets every port to",DATA.portError.toExponential(0)+" rad",""],["Detune K by 2%","pulse left over","x"]];
const LBL={computed:"Computed",assumed:"Assumed",tested:"Tested, not derived"};
const NS="http://www.w3.org/2000/svg";
const $=id=>document.getElementById(id);
const esc=s=>String(s).replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const E=DATA.events, P=DATA.path, PK=DATA.packet;
const t0=E[0].eta, t1=E[E.length-1].eta;
const RMAX=260, ARM=58;
const aOf=h=>1-Math.cos(h);
function lerp(arr,x,i){let lo=0,hi=arr.length-1;if(x<=arr[0][0])return arr[0][i];if(x>=arr[hi][0])return arr[hi][i];while(hi-lo>1){const m=(lo+hi)>>1;if(arr[m][0]<=x)lo=m;else hi=m}const f=(x-arr[lo][0])/(arr[hi][0]-arr[lo][0]);return arr[lo][i]+f*(arr[hi][i]-arr[lo][i])}
const pos=(r,ang)=>[r*Math.sin(ang),-r*Math.cos(ang)];
function mk(tag,attr,parent){const e=document.createElementNS(NS,tag);for(const k in attr)e.setAttribute(k,attr[k]);(parent||sky).appendChild(e);return e}
const sky=$("sky");
const ring=mk("circle",{cx:0,cy:0,fill:"none",stroke:"var(--ring)","stroke-width":3});
const ringLbl=mk("text",{x:0,y:0,"text-anchor":"middle",fill:"var(--soft)","font-size":15});
const arm=mk("circle",{cx:0,cy:0,r:ARM,fill:"none",stroke:"var(--arm)","stroke-width":2.5,"stroke-dasharray":"5 5"});
const armLbl=mk("text",{x:0,y:6,"text-anchor":"middle",fill:"var(--soft)","font-size":13});
const trailA=mk("path",{fill:"none",stroke:"var(--ring)","stroke-width":7,"stroke-linecap":"round",opacity:.18});
const trailB=mk("path",{fill:"none",stroke:"var(--accent)","stroke-width":7,"stroke-linecap":"round",opacity:.18});
const linkA=mk("line",{stroke:"var(--arm)","stroke-width":1.5});
const linkB=mk("line",{stroke:"var(--arm)","stroke-width":1.5});
const portA=mk("circle",{r:5,fill:"var(--ring)"});
const portB=mk("circle",{r:5,fill:"var(--accent)"});
const glowA=mk("circle",{r:0,fill:"none",stroke:"var(--ring)","stroke-width":2,opacity:.5});
const glowB=mk("circle",{r:0,fill:"none",stroke:"var(--accent)","stroke-width":2,opacity:.5});
const mA=mk("circle",{fill:"var(--ring)",stroke:"var(--panel)","stroke-width":3});
const mB=mk("circle",{fill:"var(--accent)",stroke:"var(--panel)","stroke-width":3});
const tA=mk("text",{"font-size":17,"font-weight":700,fill:"var(--ink)","text-anchor":"middle"});tA.textContent="A";
const tB=mk("text",{"font-size":17,"font-weight":700,fill:"var(--ink)","text-anchor":"middle"});tB.textContent="B";
const pkt=mk("circle",{r:7,fill:"var(--accent)"});
const flash=mk("circle",{r:0,fill:"none",stroke:"var(--accent)","stroke-width":3,opacity:0});
function arc(r,a0,a1){if(Math.abs(a1-a0)<1e-4)return"";const[x0,y0]=pos(r,a0),[x1,y1]=pos(r,a1);const big=Math.abs(a1-a0)>Math.PI?1:0,sw=a1>a0?1:0;return`M${x0.toFixed(1)} ${y0.toFixed(1)}A${r.toFixed(1)} ${r.toFixed(1)} 0 ${big} ${sw} ${x1.toFixed(1)} ${y1.toFixed(1)}`}
function mass(h){let a=E[0].mA,b=E[0].mB;for(const e of E){if(e.eta<=h+1e-12){a=e.mA;b=e.mB}}return[a,b]}
function packetAt(h){if(h<PK[0][0]||h>PK[5][0])return null;if(h>PK[2][0]&&h<PK[3][0])return null;const seg=h<=PK[2][0]?[PK[0],PK[1],PK[2]]:[PK[3],PK[4],PK[5]];const s=h<=seg[1][0]?[seg[0],seg[1]]:[seg[1],seg[2]];const f=(h-s[0][0])/(s[1][0]-s[0][0]);return{y:s[0][1]+f*(s[1][1]-s[0][1]),conj:h>=PK[3][0]}}
function current(h){let c=E[0];for(const e of E)if(e.eta<=h+1e-9)c=e;return c}
// timeline
const tl=$("tl");
const frac=h=>(h-t0)/(t1-t0);
const store=document.createElement("div");store.className="store";store.style.left=(100*frac(E[3].eta))+"%";store.style.width=(100*(frac(E[4].eta)-frac(E[3].eta)))+"%";tl.appendChild(store);
const col={computed:"var(--comp)",assumed:"var(--assume)",tested:"var(--accent)"};
E.forEach((e,i)=>{if(i===1)return;const b=document.createElement("button");b.className="dot";b.type="button";b.style.left=(100*frac(e.eta))+"%";b.style.background=col[e.status];b.setAttribute("aria-label",TXT[e.name].t);b.onclick=()=>jump(e.eta);tl.appendChild(b)});
const now=document.createElement("div");now.className="now";tl.appendChild(now);
// steps list
$("steps").innerHTML=E.map((e,i)=>`<button class="step" type="button" data-i="${i}"><span class="eta">η = ${e.eta.toFixed(3)}</span><span><b>${esc(TXT[e.name].t)}</b><br>${esc(TXT[e.name].d)}</span><span class="chip c-${e.status}">${LBL[e.status]}</span></button>`).join("");
$("steps").onclick=ev=>{const b=ev.target.closest(".step");if(b){jump(E[+b.dataset.i].eta+1e-9);$("sky").scrollIntoView({behavior:"smooth",block:"center"})}};
$("kf").innerHTML=KF.map(([l,v,c])=>`<div><b class="${c}">${esc(v)}</b>${esc(l)}</div>`).join("");
let shown=null;
function card(e){if(shown===e.name)return;shown=e.name;const T=TXT[e.name];$("ev").innerHTML=`<span class="chip c-${e.status}">${LBL[e.status]}</span><h3>${esc(T.t)}</h3><div class="meta">η = ${e.eta.toFixed(4)} · scale factor a = ${e.a.toFixed(3)} · m<sub>A</sub> ${e.mA.toFixed(4)}, m<sub>B</sub> ${e.mB.toFixed(4)}</div><p>${esc(T.d)}</p>${T.f?`<div class="found">${T.f}</div>`:`<p class="meta">No geometric test needed: this step is fixed by the model's own rules.</p>`}`}
let eta=t0, playing=!matchMedia("(prefers-reduced-motion: reduce)").matches, last=null, flashT=-1, prevEv=null;
const CYCLE_S=26;
function draw(){
const a=aOf(eta), R=RMAX*a/2;
ring.setAttribute("r",R.toFixed(1));
ringLbl.setAttribute("y",(R+26).toFixed(1));ringLbl.textContent=`exterior great circle · a = ${a.toFixed(2)}`;
const cA=lerp(P,eta,1), cB=lerp(P,eta,2);
trailA.setAttribute("d",arc(R,0,cA));trailB.setAttribute("d",arc(R,0,cB));
const [ax,ay]=pos(R,cA),[bx,by]=pos(R,cB);
const [ma,mb]=mass(eta);
const conj=eta>=E[4].eta;
const yA=conj?cA+DATA.d:cA, yB=conj?cB:cB+DATA.d;
const [pax,pay]=pos(ARM,yA),[pbx,pby]=pos(ARM,yB);
portA.setAttribute("cx",pax);portA.setAttribute("cy",pay);portB.setAttribute("cx",pbx);portB.setAttribute("cy",pby);
for(const[l,x1,y1,x2,y2]of[[linkA,ax,ay,pax,pay],[linkB,bx,by,pbx,pby]]){l.setAttribute("x1",x1);l.setAttribute("y1",y1);l.setAttribute("x2",x2);l.setAttribute("y2",y2)}
armLbl.textContent=conj?"conjugate arm":"shortcut arm";
const rA=9+9*ma, rB=9+9*mb;
mA.setAttribute("cx",ax);mA.setAttribute("cy",ay);mA.setAttribute("r",rA);
mB.setAttribute("cx",bx);mB.setAttribute("cy",by);mB.setAttribute("r",rB);
glowA.setAttribute("cx",ax);glowA.setAttribute("cy",ay);glowA.setAttribute("r",ma>0.99?rA+7:0);
glowB.setAttribute("cx",bx);glowB.setAttribute("cy",by);glowB.setAttribute("r",mb>0.99?rB+7:0);
const off=(x,y,r)=>{const n=Math.hypot(x,y)||1;return[x+(x/n)*(r+16),y+(y/n)*(r+16)+6]};
const [lax,lay]=off(ax,ay,rA),[lbx,lby]=off(bx,by,rB);
tA.setAttribute("x",lax);tA.setAttribute("y",lay);tB.setAttribute("x",lbx);tB.setAttribute("y",lby);
const p=packetAt(eta);
if(p){const[x,y]=pos(ARM,p.y);pkt.setAttribute("cx",x);pkt.setAttribute("cy",y);pkt.setAttribute("r",7)}else pkt.setAttribute("r",0);
const e=current(eta);card(e);
if(prevEv!==e.name){prevEv=e.name;flashT=0;const fx=e.name.startsWith("A")?[ax,ay]:e.name.startsWith("B")?[bx,by]:[ax,ay];flash.setAttribute("cx",fx[0]);flash.setAttribute("cy",fx[1])}
if(flashT>=0&&flashT<1){flash.setAttribute("r",20+40*flashT);flash.setAttribute("opacity",(1-flashT).toFixed(2))}else flash.setAttribute("opacity",0);
now.style.left=(100*frac(eta))+"%";
$("scrub").value=Math.round(1000*frac(eta));
$("clock").textContent=`η = ${eta.toFixed(3)} (${(eta/Math.PI).toFixed(3)}π)`;
}
function jump(h){eta=Math.min(t1,Math.max(t0,h));draw()}
$("scrub").oninput=ev=>{eta=t0+(t1-t0)*ev.target.value/1000;draw()};
$("play").onclick=()=>{playing=!playing;$("play").textContent=playing?"Pause":"Play";if(playing&&eta>=t1)eta=t0};
$("play").textContent=playing?"Pause":"Play";
// throat
const W={N:DATA.N,D:DATA.D}, REST=DATA.rest, TMAX=DATA.N[DATA.N.length-1][0];
const neck={};
for(const k of["N","D"]){
const s=$("n"+k), ser=W[k];
const mn=ser.reduce((m,r)=>r[1]<m[1]?r:m,ser[0]);
$("f"+k).textContent=(100*(1-mn[1]/REST)).toFixed(2)+"%";
const g=(t,a)=>mk(t,a,s);
g("text",{x:200,y:24,"text-anchor":"middle","font-size":17,"font-weight":700,fill:"var(--ink)"}).textContent=k==="N"?"Free scalar waist (N)":"Fixed scalar waist (D)";
const shape=g("path",{fill:"var(--bg)",stroke:k==="N"?"var(--ring)":"var(--accent)","stroke-width":3});
g("line",{x1:60,x2:340,y1:150,y2:150,stroke:"var(--line)","stroke-dasharray":"4 4"});
const wl=g("line",{y1:150,y2:150,stroke:"var(--ink)","stroke-width":2});
const wt=g("text",{x:200,y:48,"text-anchor":"middle","font-size":14,fill:"var(--ink)"});
// sparkline 40..360 x, 230..310 y
const ws=ser.map(r=>r[1]), lo=Math.min(...ws), hi=Math.max(...ws);
const X=t=>40+320*t/TMAX, Y=w=>352-72*(w-lo)/(hi-lo);
g("line",{x1:40,x2:360,y1:Y(REST),y2:Y(REST),stroke:"var(--line)","stroke-width":1.5});
g("text",{x:362,y:Y(REST)+4,"font-size":13,fill:"var(--soft)"}).textContent="rest";
g("path",{d:"M"+ser.map(r=>`${X(r[0]).toFixed(1)} ${Y(r[1]).toFixed(1)}`).join("L"),fill:"none",stroke:k==="N"?"var(--ring)":"var(--accent)","stroke-width":2});
g("text",{x:40,y:374,"font-size":13,fill:"var(--soft)"}).textContent="t = 0";
g("text",{x:360,y:374,"font-size":13,fill:"var(--soft)","text-anchor":"end"}).textContent="t = "+TMAX;
g("circle",{cx:X(mn[0]),cy:Y(mn[1]),r:4,fill:"var(--ink)"});
const cur=g("circle",{r:6,fill:k==="N"?"var(--ring)":"var(--accent)",stroke:"var(--panel)","stroke-width":2});
neck[k]={shape,wl,wt,cur,ser,X,Y};
}
function profile(w){const H=80,rim=118,base=62,ex=5;const c=base*(1+ex*(w/REST-1));const pts=[];for(let i=0;i<=40;i++){const z=-H+2*H*i/40;const f=(Math.cosh(z/45)-1)/(Math.cosh(H/45)-1);pts.push([c+(rim-c)*f,z])}const L=pts.map(([r,z])=>`${(200-r).toFixed(1)} ${(150+z).toFixed(1)}`),Rr=pts.slice().reverse().map(([r,z])=>`${(200+r).toFixed(1)} ${(150+z).toFixed(1)}`);return{d:"M"+L.join("L")+"L"+Rr.join("L")+"Z",c}}
let tt=0, tplay=playing;
function drawThroat(){for(const k of["N","D"]){const n=neck[k];const w=lerp(n.ser,tt,1);const pr=profile(w);n.shape.setAttribute("d",pr.d);n.wl.setAttribute("x1",200-pr.c);n.wl.setAttribute("x2",200+pr.c);n.wt.textContent=`waist ${w.toFixed(4)} (${(100*(w/REST-1)).toFixed(2)}%)`;n.cur.setAttribute("cx",n.X(tt));n.cur.setAttribute("cy",n.Y(w))}$("tclock").textContent=`t = ${tt.toFixed(2)}`;$("tscrub").value=Math.round(500*tt/TMAX)}
$("tscrub").oninput=ev=>{tt=TMAX*ev.target.value/500;drawThroat()};
$("tplay").onclick=()=>{tplay=!tplay;$("tplay").textContent=tplay?"Pause throat":"Play throat";if(tplay&&tt>=TMAX)tt=0};
$("tplay").textContent=tplay?"Pause throat":"Play throat";
function tick(ts){const dt=last==null?0:Math.min(0.1,(ts-last)/1000);last=ts;
if(playing){eta+=dt*(t1-t0)/CYCLE_S;if(eta>=t1){eta=t1;playing=false;$("play").textContent="Replay";setTimeout(()=>{if(!playing&&eta>=t1){eta=t0;playing=true;$("play").textContent="Pause"}},2500)}}
if(flashT>=0)flashT+=dt*1.6;
if(tplay){tt+=dt*TMAX/20;if(tt>=TMAX)tt=0}
draw();drawThroat();requestAnimationFrame(tick)}
draw();drawThroat();requestAnimationFrame(tick);
}
</script>
"""


def main() -> None:
    OUT.write_text(build())
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
