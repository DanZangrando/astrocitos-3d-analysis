"use client";

import { useCallback, useEffect, useState } from "react";
import ReactMarkdown from "react-markdown";
import { Aviso, Boton, Cargando, Cifra, Tarjeta, Titulo } from "@/components/Comunes";
import { enviar, fijo, intervalo, pedir, valorP } from "@/lib/api";
import { useJSON } from "@/lib/usar";

type Muestra = { muestra: string; n: number; N: number; semilla: number; creada: string; revisadas: number; revisores: string[]; nota: string };
type Lista = { muestras: Muestra[]; N: number; sugeridos: { semiancho: number; n: number }[] };
type Siguiente = { codigo: string | null; hechas: number; total: number };
type Sholl = { codigo: string; curva: { r: number; n: number }[]; resumen: { radio_critico_um?: number; maximo?: number; auc?: number; longitud_um?: number; ramas?: number; extremos?: number } };
type Prop = { revisadas: number; astrocito: number; no_astrocito: number; no_se: number; n: number; precision: number | null; ic95: (number | null)[]; fdr: number | null; fdr_ic95: (number | null)[]; precision_si_no_se_es_falso: number | null; precision_si_no_se_es_verdadero: number | null };
type Resultados = {
  revisores: string[]; revisadas: number; total_muestra: number; completa: boolean; censo: boolean; total: Prop;
  falsos_esperados: { N: number; falsos: number; ic95: number[] } | null; por_grupo: Record<string, Prop>;
  diferencia_grupos: { grupos: string[]; diferencia: number | null; ic95: (number | null)[]; p_fisher: number | null } | null;
  por_animal: (Prop & { grupo: string; carpeta: string; N: number })[];
  acuerdo: { revisores: string[]; comunes: number; acuerdo: number | null; kappa: number | null }[];
  tasa_seleccion: { grupo: string; carpeta: string; nucleos_lejos_del_borde: number; pasan_cascara: number; finales: number; fraccion_finales: number }[];
};

const NOMBRE: Record<string, string> = { CTL: "Control", Hypoxia: "Hipoxia" };
const pct = (v: number | null | undefined, d = 1) => (typeof v === "number" ? `${fijo(v * 100, d)} %` : "—");
const icPct = (ic: (number | null)[] | undefined) => (ic && ic[0] !== null && ic[1] !== null ? `${fijo((ic[0] as number) * 100, 1)} a ${fijo((ic[1] as number) * 100, 1)} %` : "—");
const th = "text-left font-semibold px-2 py-1.5 border-b border-gray-200";
const td = "px-2 py-1 whitespace-nowrap";

function Crear({ lista, alCrear }: { lista: Lista; alCrear: (id: string) => void }) {
  const sugerido = lista.sugeridos.find((s) => s.semiancho === 0.03)?.n ?? 300;
  const [n, setN] = useState(sugerido);
  const [semilla, setSemilla] = useState(20261215);
  const [importar, setImportar] = useState(true);
  const [error, setError] = useState<string | null>(null);
  const hayPrevias = lista.muestras.some((m) => m.revisadas > 0);
  const crear = async () => {
    try {
      const r = await enviar<{ muestra: string }>("/api/validacion", { n, semilla, importar: hayPrevias && importar });
      alCrear(r.muestra);
    } catch (e) { setError(e instanceof Error ? e.message : String(e)); }
  };
  return (
    <div className="space-y-2 text-sm">
      <p>Población: <strong className="cifras">{lista.N}</strong> astrocitos finales. Para una precisión esperada de 0,9, el intervalo del 95 % queda en{" "}
        {lista.sugeridos.map((s, i) => <span key={s.semiancho}>{i ? ", " : ""}<button type="button" className="underline text-acento cifras" onClick={() => setN(s.n)}>± {fijo(s.semiancho * 100, 0)} puntos con {s.n}</button></span>)}.
        {" "}O <button type="button" className="underline text-acento" onClick={() => setN(lista.N)}>revisar todas ({lista.N})</button>, en un orden al azar y a ciegas.</p>
      <div className="flex flex-wrap items-end gap-3">
        <label className="flex flex-col text-xs text-gray-600">Células<input type="number" min={1} max={lista.N} value={n} onChange={(e) => setN(Number(e.target.value))} className="border rounded px-2 py-1 w-28 text-sm text-gray-900" /></label>
        <label className="flex flex-col text-xs text-gray-600">Semilla<input type="number" value={semilla} onChange={(e) => setSemilla(Number(e.target.value))} className="border rounded px-2 py-1 w-36 text-sm text-gray-900" /></label>
        <Boton onClick={crear}>{n === lista.N ? "Validar todas" : "Sortear muestra"}</Boton>
      </div>
      {hayPrevias && <label className="flex items-center gap-2 text-xs text-gray-700"><input type="checkbox" className="accent-catedra" checked={importar} onChange={(e) => setImportar(e.target.checked)} />Traer las decisiones ya tomadas sobre las mismas células en otras muestras (mismo revisor)</label>}
      <p className="text-xs text-gray-600">Al azar, estratificada por animal en proporción a sus células, con códigos ciegos. La semilla queda guardada: con la misma semilla sale la misma muestra.</p>
      {error && <Aviso tipo="mal">{error}</Aviso>}
    </div>
  );
}

/** Curva de Sholl de la célula que se revisa: intersecciones contra el radio. */
function CurvaSholl({ url }: { url: string }) {
  const { datos: s } = useJSON<Sholl>(url, 0);
  if (!s) return <div className="h-48" />;
  if (!s.curva.length) return <p className="text-xs text-gray-600">Sin curva de Sholl en la corrida.</p>;
  const W = 300, H = 170, m = { i: 30, d: 8, a: 8, b: 26 };
  const rmax = Math.max(...s.curva.map((p) => p.r)), nmax = Math.max(1, ...s.curva.map((p) => p.n));
  const X = (r: number) => m.i + (r / rmax) * (W - m.i - m.d);
  const Y = (n: number) => H - m.b - (n / nmax) * (H - m.a - m.b);
  const camino = s.curva.map((p, i) => `${i ? "L" : "M"}${X(p.r).toFixed(1)},${Y(p.n).toFixed(1)}`).join("");
  const r = s.resumen;
  return (
    <div className="text-xs text-gray-700">
      <svg viewBox={`0 0 ${W} ${H}`} className="w-full max-w-xs" role="img" aria-label="Curva de Sholl">
        <line x1={m.i} x2={W - m.d} y1={H - m.b} y2={H - m.b} stroke="#9ca3af" />
        <line x1={m.i} x2={m.i} y1={m.a} y2={H - m.b} stroke="#9ca3af" />
        {[0, 5, 10, 15, 20, 25].filter((t) => t <= rmax).map((t) => <text key={t} x={X(t)} y={H - m.b + 13} fontSize="10" textAnchor="middle" fill="#4b5563">{t}</text>)}
        <text x={(W + m.i) / 2} y={H - 2} fontSize="10" textAnchor="middle" fill="#4b5563">Radio (µm)</text>
        {[0, nmax].map((t) => <text key={t} x={m.i - 4} y={Y(t) + 3} fontSize="10" textAnchor="end" fill="#4b5563">{t}</text>)}
        <path d={camino} fill="none" stroke="#db2777" strokeWidth="1.8" />
      </svg>
      <p className="cifras">Máximo {r.maximo != null ? fijo(r.maximo, 0) : "—"} cruces · radio crítico {r.radio_critico_um != null ? fijo(r.radio_critico_um, 1) : "—"} µm · AUC {r.auc != null ? fijo(r.auc, 1) : "—"}</p>
      <p className="cifras">Esqueleto {r.longitud_um != null ? fijo(r.longitud_um, 0) : "—"} µm · {r.ramas ?? "—"} ramas · {r.extremos ?? "—"} extremos</p>
    </div>
  );
}

function Revisar({ muestra }: { muestra: string }) {
  const [revisor, setRevisor] = useState("");
  const [fijado, setFijado] = useState<string | null>(null);
  const [sig, setSig] = useState<Siguiente | null>(null);
  const [anterior, setAnterior] = useState<string | null>(null);
  const [corrigiendo, setCorrigiendo] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);
  const base = `/api/validacion/${encodeURIComponent(muestra)}`;
  useEffect(() => { try { setRevisor(localStorage.getItem("revisor") ?? ""); } catch {} }, []);
  useEffect(() => {
    if (!fijado) return;
    pedir<Siguiente>(`${base}/siguiente?revisor=${encodeURIComponent(fijado)}`).then(setSig).catch((e) => setError(String(e)));
  }, [fijado, base]);
  const decidir = useCallback(async (decision: string, codigo?: string) => {
    const c = codigo ?? corrigiendo ?? sig?.codigo;
    if (!c || !fijado) return;
    try {
      const r = await enviar<Siguiente>(`${base}/decision`, { codigo: c, revisor: fijado, decision }, "PUT");
      setAnterior(c);
      setCorrigiendo(null);
      setSig(r);
    } catch (e) { setError(e instanceof Error ? e.message : String(e)); }
  }, [sig, fijado, base, corrigiendo]);
  useEffect(() => {
    const tecla = (e: KeyboardEvent) => {
      if ((e.target as HTMLElement)?.tagName === "INPUT") return;
      const k = e.key.toLowerCase();
      if (k === "a") decidir("astrocito");
      else if (k === "n") decidir("no_astrocito");
      else if (k === "s" || k === "?") decidir("no_se");
    };
    window.addEventListener("keydown", tecla);
    return () => window.removeEventListener("keydown", tecla);
  }, [decidir]);

  if (!fijado) return (
    <form className="flex items-end gap-3 text-sm" onSubmit={(e) => { e.preventDefault(); if (revisor.trim()) { try { localStorage.setItem("revisor", revisor.trim()); } catch {} setFijado(revisor.trim()); } }}>
      <label className="flex flex-col text-xs text-gray-600">Quién revisa<input value={revisor} onChange={(e) => setRevisor(e.target.value)} placeholder="Iniciales" className="border rounded px-2 py-1 w-40 text-sm text-gray-900" /></label>
      <Boton type="submit" disabled={!revisor.trim()}>Empezar</Boton>
    </form>
  );
  if (error) return <Aviso tipo="mal">{error}</Aviso>;
  if (!sig) return <Cargando />;
  return (
    <div className="space-y-3">
      <div className="flex flex-wrap items-center justify-between gap-2 text-sm">
        <span>Revisa <strong>{fijado}</strong> · <span className="cifras">{sig.hechas} de {sig.total}</span></span>
        <div className="h-2 flex-1 min-w-40 max-w-md bg-gray-100 rounded-full overflow-hidden"><div className="h-full bg-catedra" style={{ width: `${(100 * sig.hechas) / Math.max(sig.total, 1)}%` }} /></div>
        <button type="button" className="text-xs underline text-gray-600" onClick={() => { setFijado(null); setSig(null); }}>Cambiar revisor</button>
      </div>
      {(corrigiendo ?? sig.codigo) === null ? <Aviso tipo="bien">Terminaste la muestra. Los resultados están abajo.</Aviso> : (
        <>
          <p className="text-sm"><strong>¿La célula marcada es un astrocito GFAP+?</strong> <span className="text-gray-600">1: GFAP sola, las marcas señalan el núcleo. 2: DAPI (azul) y GFAP (verde) con el contorno del núcleo; los dos son los planos del núcleo ± 3 µm. 3: lo que se midió, la proyección de GFAP con el esqueleto de esta célula (amarillo), el núcleo (cian) y los círculos de Sholl cada 5 µm.</span></p>
          <div className="flex flex-wrap items-start gap-4">
            {/* eslint-disable-next-line @next/next/no-img-element */}
            <img key={corrigiendo ?? sig.codigo} src={`${base}/recorte/${corrigiendo ?? sig.codigo}.png`} alt={`Célula ${corrigiendo ?? sig.codigo}`} className="w-full max-w-5xl rounded border border-gray-200 bg-black" />
            <CurvaSholl key={`s-${corrigiendo ?? sig.codigo}`} url={`${base}/sholl/${corrigiendo ?? sig.codigo}`} />
          </div>
          <div className="flex flex-wrap items-center gap-2">
            <span className="text-xs text-gray-500 cifras mr-2">{corrigiendo ? `Corrigiendo ${corrigiendo}` : sig.codigo}</span>
            <Boton onClick={() => decidir("astrocito")}>Astrocito (A)</Boton>
            <Boton secundario onClick={() => decidir("no_astrocito")}>No es astrocito (N)</Boton>
            <Boton secundario onClick={() => decidir("no_se")}>No se puede decidir (S)</Boton>
            {anterior && !corrigiendo && <button type="button" className="text-xs underline text-gray-600 ml-2" onClick={() => setCorrigiendo(anterior)}>Volver a la anterior ({anterior})</button>}
            {corrigiendo && <button type="button" className="text-xs underline text-gray-600 ml-2" onClick={() => setCorrigiendo(null)}>Cancelar</button>}
          </div>
        </>
      )}
    </div>
  );
}

function TablaProp({ filas, sinIc = false }: { filas: { nombre: string; p: Prop; N?: number }[]; sinIc?: boolean }) {
  return (
    <div className="overflow-x-auto border border-gray-200 rounded-lg">
      <table className="text-sm cifras w-full">
        <thead className="bg-gray-50"><tr><th className={th}></th>{filas.some((f) => f.N) && <th className={th}>N</th>}<th className={th}>Revisadas</th><th className={th}>Astrocito</th><th className={th}>No</th><th className={th}>No se sabe</th><th className={th}>{sinIc ? "Aceptadas / decididas" : "Precisión"}</th>{!sinIc && <th className={th}>IC 95 %</th>}<th className={th}>{sinIc ? "Rechazadas / decididas" : "Falsos descubrimientos"}</th></tr></thead>
        <tbody>{filas.map(({ nombre, p, N }) => (
          <tr key={nombre} className="border-t border-gray-100"><td className={td}>{nombre}</td>{filas.some((f) => f.N) && <td className={td}>{N ?? "—"}</td>}<td className={td}>{p.revisadas}</td><td className={td}>{p.astrocito}</td><td className={td}>{p.no_astrocito}</td><td className={td}>{p.no_se}</td><td className={`${td} font-semibold`}>{pct(p.precision)}</td>{!sinIc && <td className={td}>{icPct(p.ic95)}</td>}<td className={td}>{pct(p.fdr)}</td></tr>
        ))}</tbody>
      </table>
    </div>
  );
}

function VerResultados({ muestra, version }: { muestra: string; version: number }) {
  const { datos: r, error } = useJSON<Resultados>(`/api/validacion/${encodeURIComponent(muestra)}/resultados`, version);
  if (!r) return <Cargando error={error} />;
  if (!r.revisadas) return <p className="text-sm text-gray-600">Todavía no hay células revisadas.</p>;
  const t = r.total;
  const d = r.diferencia_grupos;
  return (
    <div className="space-y-4">
      {r.censo && <Aviso tipo="nota">Revisión manual del <strong>100 % de las células que el algoritmo seleccionó</strong> ({r.total_muestra}), una por una: no es una muestra ni una estimación. Los núcleos que el algoritmo descartó no se revisan, porque el objetivo es que los seleccionados sean astrocitos, no encontrarlos todos.</Aviso>}
      {!r.completa && <Aviso>Revisadas {r.revisadas} de {r.total_muestra}: los números son parciales hasta terminar.</Aviso>}
      {r.censo && <p className="text-sm">De acuerdo con el algoritmo (es astrocito): <strong className="cifras">{t.astrocito}</strong> · en desacuerdo (no es astrocito): <strong className="cifras">{t.no_astrocito}</strong> · no se pudo decidir: <strong className="cifras">{t.no_se}</strong>, de <span className="cifras">{t.revisadas}</span> revisadas.</p>}
      <div className="grid sm:grid-cols-3 gap-3">
        <Cifra n={pct(t.precision)} etiqueta={r.censo ? "De acuerdo: P(astrocito | seleccionado)" : "Precisión (VPP)"} ayuda={r.censo ? `${t.astrocito} de ${t.n} decididas` : `IC 95 % ${icPct(t.ic95)}`} />
        <Cifra n={pct(t.fdr)} etiqueta={r.censo ? "En desacuerdo: P(no astrocito | seleccionado)" : "Falsos descubrimientos"} ayuda={r.censo ? `${t.no_astrocito} de ${t.n} decididas` : `IC 95 % ${icPct(t.fdr_ic95)}`} />
        {r.censo
          ? <Cifra n={String(t.no_astrocito)} etiqueta={`Rechazadas de ${t.revisadas} revisadas`} ayuda={`${t.astrocito} aceptadas · ${t.no_se} sin decidir`} />
          : <Cifra n={r.falsos_esperados ? fijo(r.falsos_esperados.falsos, 0) : "—"} etiqueta={`Falsos esperados de ${r.falsos_esperados?.N ?? "—"}`} ayuda={r.falsos_esperados ? `IC 95 % ${intervalo(r.falsos_esperados.ic95, 0)}` : undefined} />}
      </div>
      {!r.censo && <p className="text-xs text-gray-600 cifras">IC 95 % (Clopper-Pearson): precisión {icPct(t.ic95)} · falsos descubrimientos {icPct(t.fdr_ic95)}{r.falsos_esperados ? ` · falsos esperados ${intervalo(r.falsos_esperados.ic95, 0)}` : ""}.</p>}
      <p className="text-sm text-gray-700">Sin contar las {t.no_se} que no se pudieron decidir. Si todas fueran falsas, la precisión sería {pct(t.precision_si_no_se_es_falso)}; si todas fueran astrocitos, {pct(t.precision_si_no_se_es_verdadero)}.</p>
      <TablaProp sinIc={r.censo} filas={Object.entries(r.por_grupo).map(([g, p]) => ({ nombre: NOMBRE[g] ?? g, p }))} />
      {!r.censo && d && d.diferencia !== null && <p className="text-sm">Diferencia de precisión, {NOMBRE[d.grupos[0]] ?? d.grupos[0]} − {NOMBRE[d.grupos[1]] ?? d.grupos[1]}: <strong className="cifras">{fijo(d.diferencia * 100, 1)} puntos</strong> (IC 95 % de Newcombe {icPct(d.ic95).replace(" %", "")} puntos; Fisher p = {valorP(d.p_fisher)}). Descriptivo: lo que importa es que la contaminación sea baja en los dos grupos.</p>}
      <details className="text-sm"><summary className="cursor-pointer text-acento">Por animal</summary>
        <div className="mt-2"><TablaProp sinIc={r.censo} filas={r.por_animal.map((a) => ({ nombre: `${a.carpeta}`, p: a, N: a.N }))} /></div>
      </details>
      {r.acuerdo.length > 0 && <div className="text-sm">{r.acuerdo.map((a) => <p key={a.revisores.join()}>Acuerdo entre {a.revisores.join(" y ")}: <span className="cifras">{pct(a.acuerdo)}</span> en {a.comunes} células comunes, kappa de Cohen <span className="cifras">{fijo(a.kappa, 2)}</span>. La decisión final es la unánime; si discrepan, cuenta como «no se puede decidir».</p>)}</div>}
      <details className="text-sm"><summary className="cursor-pointer text-acento">Fracción de núcleos que el método eligió, por animal</summary>
        <div className="overflow-x-auto border border-gray-200 rounded-lg mt-2"><table className="text-sm cifras w-full">
          <thead className="bg-gray-50"><tr><th className={th}>Animal</th><th className={th}>Núcleos lejos del borde</th><th className={th}>Pasan la cáscara</th><th className={th}>Astrocitos finales</th><th className={th}>Fracción</th></tr></thead>
          <tbody>{r.tasa_seleccion.map((a) => <tr key={a.carpeta} className="border-t border-gray-100"><td className={td}>{NOMBRE[a.grupo] ?? a.grupo} · {a.carpeta}</td><td className={td}>{a.nucleos_lejos_del_borde}</td><td className={td}>{a.pasan_cascara}</td><td className={td}>{a.finales}</td><td className={td}>{pct(a.fraccion_finales)}</td></tr>)}</tbody>
        </table></div>
        <p className="text-xs text-gray-600 mt-1">Descriptivo: muestra si la regla elige en proporciones parecidas en los dos grupos. No es la sensibilidad (no se revisaron los descartados).</p>
      </details>
      <div className="flex flex-col gap-1 text-sm">
        <a href={`/api/validacion/${encodeURIComponent(muestra)}/informe.pdf`} className="underline text-acento">Descargar el informe en PDF para la especialista{r.revisores.length > 1 ? " (decisión unánime)" : ""}</a>
        {r.revisores.length > 1 && r.revisores.map((rv) => <a key={rv} href={`/api/validacion/${encodeURIComponent(muestra)}/informe.pdf?revisor=${encodeURIComponent(rv)}`} className="underline text-acento">Informe con las decisiones de {rv}</a>)}
        <span className="text-xs text-gray-600">Resumen, la decisión de cada código y la imagen de cada célula con casillas para que marque si está de acuerdo. No dice el grupo ni el animal. Con todas las células pesa unos 55 MB y tarda unos minutos.</span>
        <a href={`/api/validacion/${encodeURIComponent(muestra)}/decisiones.csv`} className="underline text-acento">Descargar la muestra con las decisiones (CSV, con grupo y animal: la clave de los códigos)</a>
      </div>
    </div>
  );
}

export default function Validacion() {
  const [version, setVersion] = useState(0);
  const { datos: lista, error } = useJSON<Lista>("/api/validacion", version);
  const [elegida, setElegida] = useState<string | null>(null);
  const [verResultados, setVerResultados] = useState(false);
  const [texto, setTexto] = useState<string | null>(null);
  useEffect(() => { fetch("/api/documentos/validacion").then((r) => (r.ok ? r.text() : null)).then(setTexto).catch(() => setTexto(null)); }, []);
  useEffect(() => { if (lista && !elegida && lista.muestras.length) setElegida(lista.muestras[lista.muestras.length - 1].muestra); }, [lista, elegida]);
  if (!lista) return <div><Titulo>Validación de la selección</Titulo><Cargando error={error} /></div>;
  return (
    <div className="space-y-4">
      <Titulo sub={<>Revisión a ciegas de una muestra al azar de los astrocitos que eligió el método. Estima la <strong>precisión</strong>: de los que el método llama astrocito, cuántos lo son. No estima la sensibilidad: el objetivo es medir astrocitos seguros, elegidos igual en las dos condiciones, no encontrarlos todos.</>}>
        Validación de la selección
      </Titulo>
      <div className="grid lg:grid-cols-2 gap-4">
        <Tarjeta titulo="Muestras">
          {lista.muestras.length > 0 && (
            <ul className="text-sm space-y-1 mb-3">{lista.muestras.map((m) => (
              <li key={m.muestra}><label className="flex items-center gap-2"><input type="radio" name="muestra" checked={elegida === m.muestra} onChange={() => setElegida(m.muestra)} className="accent-catedra" />
                <span className="cifras">{m.muestra}</span><span className="text-gray-600">· {m.revisadas} de {m.n} revisadas{m.revisores.length ? ` · ${m.revisores.join(", ")}` : ""}</span></label></li>
            ))}</ul>
          )}
          <Crear lista={lista} alCrear={(id) => { setElegida(id); setVersion((v) => v + 1); }} />
        </Tarjeta>
        <Tarjeta titulo="Cómo revisar">
          <ul className="text-sm list-disc pl-5 space-y-1">
            <li>Cada célula aparece con un código; no se ve el grupo ni el animal.</li>
            <li>Mirá si el núcleo marcado tiene alrededor un cuerpo con prolongaciones GFAP+ propias. El panel 3 y la curva muestran lo que se midió de esa célula; la decisión es si es un astrocito. Teclas: <kbd>A</kbd> astrocito, <kbd>N</kbd> no, <kbd>S</kbd> no se puede decidir.</li>
            <li>Lo ideal: dos personas revisan la misma muestra por separado (cada una con sus iniciales).</li>
            <li>Las decisiones quedan en <code>data/validacion/&lt;muestra&gt;/decisiones.csv</code>; se puede parar y seguir después.</li>
          </ul>
        </Tarjeta>
      </div>
      {elegida && <Tarjeta titulo="Revisar"><Revisar key={elegida} muestra={elegida} /></Tarjeta>}
      {elegida && (
        <Tarjeta titulo="Resultados" extra={verResultados ? <button type="button" className="text-xs underline" onClick={() => setVersion((v) => v + 1)}>Actualizar</button> : undefined}>
          {verResultados ? <VerResultados muestra={elegida} version={version} /> : (
            <div className="text-sm space-y-2">
              <p className="text-gray-700">Ocultos mientras se revisa: muestran grupo y animal, y mirarlos en el medio rompe la revisión a ciegas.</p>
              <Boton secundario onClick={() => setVerResultados(true)}>Ver resultados</Boton>
            </div>
          )}
        </Tarjeta>
      )}
      {texto && <Tarjeta titulo="Qué se valida y cómo explicarlo"><div className="prose prose-sm max-w-none"><ReactMarkdown>{texto}</ReactMarkdown></div></Tarjeta>}
    </div>
  );
}
