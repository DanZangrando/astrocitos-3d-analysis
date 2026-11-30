"use client";

import Link from "next/link";
import { useMemo, useState } from "react";
import { Aviso, Cargando, Tarjeta, Titulo } from "@/components/Comunes";
import { DispersionCelulas, Lineas, PorAnimal, tono, type Serie } from "@/components/Graficos";
import { fijo, intervalo, valorP, type S } from "@/lib/api";
import { useDatos } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

type Celulas = S["Celulas"];
type MetricaC = S["MetricaCelulas"];
type Metrica = { clave: string; etiqueta: string; unidad: string };
const GRUPOS = ["CTL", "Hypoxia"];

/** p muy chicos en notación científica legible (1,2·10⁻²¹); el resto con 3 decimales. */
function pChico(p: number | null | undefined): string {
  if (typeof p !== "number" || !Number.isFinite(p)) return "—";
  if (p >= 0.001) return valorP(p);
  const [mant, exp] = p.toExponential(1).split("e");
  const sup = String(Number(exp)).replace(/-/g, "⁻").replace(/\d/g, (d) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[Number(d)]);
  return `${mant.replace(".", ",")}·10${sup}`;
}

const th = "text-left font-semibold px-2 py-1.5 border-b border-gray-200 align-bottom";
const td = "px-2 py-1 whitespace-nowrap";

function ControlNegativo({ m }: { m: MetricaC }) {
  const c = m.control_negativo;
  if (!c) return <Aviso tipo="nota">{m.error ?? "Sin control negativo para esta métrica."}</Aviso>;
  return (
    <div className="space-y-3">
      <p className="text-sm"><strong>El test por células distingue animales que recibieron el mismo tratamiento.</strong> Se compararon por células los {c.n_pares} pares de animales del <em>mismo</em> grupo:{" "}
        <strong className="cifras">{c.significativos_mann_whitney} de {c.n_pares}</strong> dan p &lt; 0,05 con Mann-Whitney y <strong className="cifras">{c.significativos_t} de {c.n_pares}</strong> con t, cuando si las células fueran réplicas se esperarían {fijo(c.esperado_si_las_celulas_fueran_replicas, 2)}.
        Por eso una prueba por células entre control e hipoxia mide, sobre todo, cuánto difieren los animales entre sí.</p>
      <div className="overflow-x-auto border border-gray-200 rounded-lg">
        <table className="text-sm cifras w-full">
          <thead className="bg-gray-50"><tr><th className={th}>Grupo</th><th className={th}>Animal 1 (células)</th><th className={th}>Animal 2 (células)</th><th className={th}>p Mann-Whitney</th><th className={th}>p t</th></tr></thead>
          <tbody>{c.pares.map((p) => (
            <tr key={`${p.animal_1}${p.animal_2}`} className="border-t border-gray-100"><td className={td}>{p.grupo === "Hypoxia" ? "Hipoxia" : "Control"}</td><td className={td}>{p.animal_1} ({p.n[0]})</td><td className={td}>{p.animal_2} ({p.n[1]})</td><td className={td}>{pChico(p.p_mann_whitney)}</td><td className={td}>{pChico(p.p_t)}</td></tr>
          ))}</tbody>
        </table>
      </div>
      <p className="text-xs text-gray-600">Mediana del p: {pChico(c.mediana_p_mann_whitney)} (Mann-Whitney) y {pChico(c.mediana_p_t)} (t). Estas pruebas no comparan tratamientos: son el control de por qué no se usan.</p>
    </div>
  );
}

function Desplazamiento({ m, met, colores }: { m: MetricaC; met: Metrica; colores: Record<string, string> }) {
  const [enPct, setEnPct] = useState(true);
  const f = m.funcion_desplazamiento;
  if (!f) return null;
  const u = met.unidad ? ` (${met.unidad})` : "";
  const dif: Serie = enPct
    ? { nombre: "Diferencia en % de la mediana del decil control", color: "#6b2885", ancho: 2.5, puntos: f.deciles.map((d) => ({ x: d.decil * 100, y: d.porcentaje ?? NaN })) }
    : { nombre: `Diferencia estimada${u} e IC 95 %`, color: "#6b2885", ancho: 2.5, puntos: f.deciles.map((d) => ({ x: d.decil * 100, y: d.diferencia ?? NaN })),
        banda: f.deciles.map((d) => ({ x: d.decil * 100, y0: d.ic95[0] ?? 0, y1: d.ic95[1] ?? 0 })) };
  const animales: Serie[] = f.animales.map((a) => ({ nombre: a.animal, rotulo: a.animal, color: colores[a.grupo], tenue: true, ancho: 1.4,
    puntos: a.deciles.map((v, k) => ({ x: f.deciles[k]?.decil * 100, y: v ?? NaN })).filter((p) => Number.isFinite(p.y)) }));
  return (
    <div className="grid lg:grid-cols-2 gap-4">
      <div className="min-w-0">
        <div className="inline-flex rounded-md border border-gray-300 overflow-hidden text-xs mb-2" role="group" aria-label="Unidad de la diferencia">
          <button onClick={() => setEnPct(true)} aria-pressed={enPct} className={`px-2.5 py-1 ${enPct ? "bg-catedra text-white" : "bg-white"}`}>En %</button>
          <button onClick={() => setEnPct(false)} aria-pressed={!enPct} className={`px-2.5 py-1 border-l border-gray-300 ${!enPct ? "bg-catedra text-white" : "bg-white"}`}>Absoluta, con IC</button>
        </div>
        <Lineas series={[dif]} ejeX="Decil de las células de cada animal" ejeY={enPct ? "Hipoxia − control (%)" : `Hipoxia − control${u}`} marcasX={(v) => `${v}`} alto={280} />
        <p className="text-xs text-gray-600">Cada decil se calcula dentro de cada animal y se compara entre animales (4 contra 3). {enPct ? "El módulo no da el IC del %, sólo el de la diferencia absoluta." : "Banda: IC 95 % de Welch entre animales en cada decil."}</p>
        <p className="text-sm mt-1">Prueba global ({f.test_global.estadistico}): p perm. <strong className="cifras">{valorP(f.test_global.p_perm)}</strong> ({f.test_global.n_asignaciones} asignaciones).</p>
      </div>
      <div className="min-w-0">
        <Lineas series={animales} ejeX="Decil" ejeY={`${met.etiqueta}${u}`} marcasX={(v) => `${v}`} alto={280} />
      </div>
    </div>
  );
}

function Morfotipos({ m, met, colores, nombres }: { m: MetricaC; met: Metrica; colores: Record<string, string>; nombres: Record<string, string> }) {
  const mo = m.morfotipos;
  if (!mo) return null;
  return (
    <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,20rem)] gap-4">
      <PorAnimal grupos={GRUPOS} colores={colores} nombres={nombres} ejeY='Proporción de células "grandes"' celulas={[]} decimales={2}
        animales={mo.animales.map((a) => ({ grupo: a.grupo, animal: a.animal, valor: a.proporcion_grandes }))}
        resumen={Object.fromEntries(GRUPOS.map((g) => [g, { media: mo.por_grupo[g] ?? null, ee: null, n: 0 }]))} />
      <div className="text-sm space-y-2">
        <p><strong>Corte declarado:</strong> {fijo(mo.corte.valor, 1)} {met.unidad}, el percentil {fijo(mo.corte.percentil_global * 100, 0)} de todas las células juntas ({mo.corte.criterio}).</p>
        <p>Proporción de grandes: control {fijo(mo.por_grupo.CTL, 3)}, hipoxia {fijo(mo.por_grupo.Hypoxia, 3)} (media de los animales).</p>
        <p>Diferencia estimada: <strong className="cifras">{fijo(mo.diferencia.estimacion, 2)}</strong> [{intervalo(mo.diferencia.ic95, 2)}] · p perm. <span className="cifras">{valorP(mo.permutacion.p)}</span> ({mo.permutacion.n_asignaciones} asignaciones).</p>
      </div>
    </div>
  );
}

function MapaPotencia({ t, titulo }: { t: S["TablaPotencia"]; titulo: string }) {
  const animales = Array.from(new Set(t.tabla.map((c) => c.animales_por_grupo)));
  const cels = Array.from(new Set(t.tabla.map((c) => c.celulas_por_animal)));
  const celda = (a: number, c: number) => t.tabla.find((x) => x.animales_por_grupo === a && x.celulas_por_animal === c)?.potencia ?? null;
  return (
    <div className="min-w-0">
      <h4 className="text-sm font-semibold mb-1">{titulo}</h4>
      <div className="overflow-x-auto">
        <table className="text-sm cifras border-collapse">
          <thead><tr><th className="text-xs font-normal text-gray-600 text-left pr-2 pb-1">Animales por grupo ↓ · células por animal →</th>{cels.map((c) => <th key={c} className="px-2 pb-1 text-right font-semibold">{c}</th>)}</tr></thead>
          <tbody>{animales.map((a) => (
            <tr key={a}><th className="text-left pr-2 font-semibold">{a}</th>
              {cels.map((c) => { const v = celda(a, c); return (
                <td key={c} className="px-2 py-1 text-right border border-white" style={{ background: v === null ? undefined : `rgba(51, 65, 85, ${0.08 + 0.82 * v})`, color: v !== null && v > 0.55 ? "white" : "#111827" }}>{fijo(v, 2)}</td>
              ); })}
            </tr>
          ))}</tbody>
        </table>
      </div>
      <p className="text-xs text-gray-600 mt-1">Efecto: {fijo(t.efecto, 2)}{t.definicion ? ` (${t.definicion})` : ""}. {t.preparados_por_animal} preparados por animal.</p>
    </div>
  );
}

function Componentes({ m }: { m: MetricaC }) {
  const c = m.componentes_de_varianza;
  const d = m.diseno_proximo;
  if (!c) return null;
  return (
    <div className="space-y-4">
      {c.error ? <Aviso tipo="nota">{c.error}</Aviso> : (
        <div className="grid md:grid-cols-2 gap-4 text-sm">
          <table className="cifras w-full">
            <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1">Nivel</th><th className="text-right">Varianza</th></tr></thead>
            <tbody>{Object.entries(c.varianzas ?? {}).map(([k, v]) => <tr key={k} className="border-t border-gray-100"><td className="py-1">{{ animal: "Entre animales", preparado: "Entre preparados del animal", residual: "Entre células del preparado" }[k] ?? k}</td><td className="text-right">{fijo(v, v !== null && v < 10 ? 2 : 0)}</td></tr>)}</tbody>
          </table>
          <div className="space-y-1">
            <p>ICC animal {fijo(c.icc_animal, 2)} · ICC preparado {fijo(c.icc_preparado, 2)} (modelo <code>{c.formula}</code>{c.convergio === false ? ", no convergió" : ""}).</p>
            {c.efecto_de_diseno && <p>Con {fijo(c.efecto_de_diseno.celulas_por_animal_media, 0)} células por animal, el efecto de diseño es {fijo(c.efecto_de_diseno.deff_animal, 1)}: equivalen a unas <strong>{fijo(c.efecto_de_diseno.celulas_efectivas_por_animal, 1)} células independientes</strong> por animal.</p>}
            {c.efecto_de_diseno && <p className="text-xs text-gray-600">{c.efecto_de_diseno.nota}</p>}
            {c.advertencias && c.advertencias.length > 0 && <p className="text-xs text-amber-900">{c.advertencias.join(" · ")}</p>}
          </div>
        </div>
      )}
      {d && (
        <>
          <div className="grid md:grid-cols-2 gap-4">
            <MapaPotencia t={d.efecto_observado} titulo="Potencia para el efecto observado" />
            <MapaPotencia t={d.d_1} titulo="Potencia para d = 1" />
          </div>
          <p className="text-xs text-gray-600">Cada celda: potencia de una t bilateral entre animales. Más animales sube la potencia; más células por animal casi no. {d.supuestos}</p>
        </>
      )}
    </div>
  );
}

function Bootstrap({ m }: { m: MetricaC }) {
  const b = m.bootstrap_jerarquico;
  if (!b) return null;
  return (
    <div className="text-sm space-y-2">
      <table className="cifras">
        <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1 pr-4"></th><th className="pr-4">IC 95 % de la diferencia</th><th>EE</th></tr></thead>
        <tbody>
          <tr className="border-t border-gray-100"><td className="py-1 pr-4">Welch entre animales</td><td className="pr-4">{intervalo(b.ic95_welch, 1)}</td><td>{fijo(b.ee_welch, 2)}</td></tr>
          <tr className="border-t border-gray-100"><td className="py-1 pr-4">Bootstrap jerárquico ({b.n_boot} remuestras)</td><td className="pr-4">{intervalo(b.ic95_bootstrap, 1)}</td><td>{fijo(b.ee_bootstrap, 2)}</td></tr>
        </tbody>
      </table>
      <Aviso tipo="aviso">El IC del bootstrap es {fijo(b.ancho_relativo, 2)} veces el ancho del de Welch, pero <strong>no es más preciso: es optimista</strong>. Con {b.remuestras_de_animales_distintas.CTL} y {b.remuestras_de_animales_distintas.Hypoxia} remuestras distintas de animales (control e hipoxia) no hay información para estimar bien la varianza entre animales. {b.nota}</Aviso>
      <p className="text-xs text-gray-600">Método: {b.metodo}; semilla {b.semilla}. Es una nota metodológica, no un resultado.</p>
    </div>
  );
}

function Relaciones({ r, etiquetas, unidades, colores }: { r: Celulas; etiquetas: Record<string, string>; unidades: Record<string, string>; colores: Record<string, string> }) {
  const [k, setK] = useState(0);
  const rel = r.relaciones_dentro_del_animal[k];
  const { datos: pts } = useJSON<S["PuntosRelacion"]>(rel ? `/api/celulas/puntos?x=${rel.x}&y=${rel.y}` : null);
  const colorAnimal = useMemo(() => {
    const salida: Record<string, string> = {};
    GRUPOS.forEach((g) => {
      const deG = Array.from(new Set((rel?.por_animal ?? []).filter((a) => a.grupo === g).map((a) => a.animal)));
      deG.forEach((a, i) => { salida[a] = tono(colores[g], i, deG.length); });
    });
    return salida;
  }, [rel, colores]);
  if (!rel) return null;
  const nombre = (c: string) => `${etiquetas[c] ?? c}${unidades[c] ? ` (${unidades[c]})` : ""}`;
  return (
    <div className="space-y-3">
      <label className="flex flex-col gap-1 text-sm max-w-full">
        <span className="font-medium text-gray-700">Relación</span>
        <select value={k} onChange={(e) => setK(Number(e.target.value))} className="border border-gray-300 rounded-md px-2 py-1.5 bg-white max-w-full">
          {r.relaciones_dentro_del_animal.map((x, i) => <option key={i} value={i}>{nombre(x.y)} según {nombre(x.x)}</option>)}
        </select>
      </label>
      {rel.error ? <Aviso tipo="nota">{rel.error}</Aviso> : (
        <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,22rem)] gap-4">
          <div className="min-w-0">
            {!pts ? <Cargando /> : <DispersionCelulas puntos={pts.puntos} colorAnimal={colorAnimal} ejeX={nombre(rel.x)} ejeY={nombre(rel.y)} />}
            <p className="text-xs text-gray-600 mt-1">Valores crudos de cada célula. El módulo da la pendiente de cada animal en unidades estandarizadas ({rel.escala}) pero no su ordenada al origen, así que la recta de cada animal se muestra como pendiente en la tabla y no se dibuja.</p>
          </div>
          <div className="text-sm space-y-2 min-w-0">
            <table className="w-full cifras">
              <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1">Animal</th><th className="text-right">Células</th><th className="text-right">Pendiente</th><th className="text-right">r</th></tr></thead>
              <tbody>{rel.por_animal.map((a) => <tr key={a.animal} className="border-t border-gray-100"><td className="py-1" style={{ color: colorAnimal[a.animal] }}>{a.animal}</td><td className="text-right">{a.n_celulas}</td><td className="text-right">{fijo(a.pendiente, 3)}</td><td className="text-right">{fijo(a.r, 2)}</td></tr>)}</tbody>
            </table>
            {rel.media_entre_animales && <p>Pendiente media entre animales: <strong className="cifras">{fijo(rel.media_entre_animales.estimacion, 3)}</strong> [{intervalo(rel.media_entre_animales.ic95, 3)}], p {valorP(rel.media_entre_animales.p)} (gl {fijo(rel.media_entre_animales.gl, 0)}); {rel.media_entre_animales.animales_con_pendiente_positiva} de {rel.por_animal.length} animales con pendiente positiva.</p>}
            {rel.diferencia_entre_grupos && <p>Diferencia de pendientes (hipoxia − control): {fijo(rel.diferencia_entre_grupos.estimacion, 3)} [{intervalo(rel.diferencia_entre_grupos.ic95, 3)}], p Welch {valorP(rel.diferencia_entre_grupos.p_welch)}, p perm. {valorP(rel.diferencia_entre_grupos.permutacion.p)}.</p>}
            {rel.mixto && !rel.mixto.error && <p className="text-xs text-gray-600">Modelo mixto ({rel.mixto.formula}): pendiente {fijo(rel.mixto.pendiente, 3)} [{intervalo(rel.mixto.ic95_t, 3)}]{rel.mixto.advertencias.length ? `; ${rel.mixto.advertencias.join(" · ")}` : ""}.</p>}
            <p className="text-xs text-gray-600">Acá la pregunta no es el grupo: dentro de cada animal, la célula sí es una réplica válida de esa relación.</p>
          </div>
        </div>
      )}
    </div>
  );
}

export default function PaginaCelulas() {
  const { salud } = useDatos();
  const [version, setVersion] = useState(0);
  const [recalcular, setRecalcular] = useState(false);
  const { datos: r, error, cargando } = useJSON<Celulas>(`/api/celulas${recalcular ? "?recalcular=true" : ""}`, version);
  const { datos: lista } = useJSON<{ metricas: Metrica[] }>("/api/comparacion/metricas");
  const [clave, setClave] = useState<string | null>(null);
  const colores = Object.fromEntries(GRUPOS.map((g) => [g, salud?.grupos[g]?.color ?? "#6b7280"]));
  const nombres = Object.fromEntries(GRUPOS.map((g) => [g, salud?.grupos[g]?.nombre ?? g]));
  if (!r) return <div><Titulo>Las células</Titulo><Cargando error={error} /></div>;
  const etiquetas: Record<string, string> = Object.fromEntries((lista?.metricas ?? []).map((x) => [x.clave, x.etiqueta]));
  const m = r.metricas.find((x) => x.clave === clave) ?? r.metricas[0];
  const met: Metrica = lista?.metricas.find((x) => x.clave === m.clave) ?? { clave: m.clave, etiqueta: m.clave, unidad: "" };
  const p = r.procedencia;
  return (
    <div className="space-y-4">
      <Titulo sub={<>Qué se puede aprender de las {m.n_celulas} células sin tomarlas como réplicas del tratamiento. La comparación entre grupos está en <Link href="/comparacion/" className="text-acento underline">Comparación</Link>.</>}>
        Las células
      </Titulo>
      <div className="border-l-4 border-catedra bg-purple-50 rounded-r-lg p-4 text-[0.95rem] leading-relaxed">{r.respuesta}</div>
      <div className="flex flex-wrap items-end gap-x-4 gap-y-2 text-xs text-gray-600">
        <label className="flex flex-col gap-1 text-sm">
          <span className="font-medium text-gray-700">Métrica</span>
          <select value={m.clave} onChange={(e) => setClave(e.target.value)} className="border border-gray-300 rounded-md px-2 py-1.5 bg-white">
            {r.metricas.map((x) => <option key={x.clave} value={x.clave}>{etiquetas[x.clave] ?? x.clave}</option>)}
          </select>
        </label>
        <span className="pb-2">Calculado el {new Date(p.fecha).toLocaleString("es-UY", { day: "numeric", month: "short", year: "numeric", hour: "2-digit", minute: "2-digit", hourCycle: "h23" })} · commit <code>{p.commit?.slice(0, 12)}</code> · huella <code title={p.huella_entradas}>{p.huella_entradas.slice(0, 12)}</code> · {p.n_boot} remuestras, semilla {p.semilla}</span>
        <button className="pb-2 underline disabled:opacity-50" disabled={cargando} onClick={() => { setRecalcular(true); setVersion((v) => v + 1); }}>{cargando ? "Recalculando…" : "Recalcular"}</button>
      </div>
      <p className="text-sm text-gray-700">Ninguna prueba válida del efecto de la hipoxia puede dar un p menor que <strong className="cifras">{valorP(r.p_minimo_entre_grupos)}</strong> con 4 contra 3 animales, se midan las células que se midan.</p>

      <Tarjeta titulo="1. Control negativo: animales del mismo grupo, comparados por células"><ControlNegativo m={m} /></Tarjeta>
      <Tarjeta titulo="2. Función de desplazamiento: ¿se corre toda la distribución o una cola?"><Desplazamiento m={m} met={met} colores={colores} /></Tarjeta>
      <Tarjeta titulo='3. Morfotipos a ciegas: proporción de células "grandes" por animal'><Morfotipos m={m} met={met} colores={colores} nombres={nombres} /></Tarjeta>
      <Tarjeta titulo="4. Fuentes de variación y diseño del próximo experimento"><Componentes m={m} /></Tarjeta>
      <Tarjeta>
        <details>
          <summary className="cursor-pointer font-semibold titulo text-[0.95rem]">Nota metodológica: bootstrap jerárquico contra Welch</summary>
          <div className="mt-3"><Bootstrap m={m} /></div>
        </details>
      </Tarjeta>
      <Tarjeta titulo="5. Relaciones dentro del animal"><Relaciones r={r} etiquetas={etiquetas} unidades={Object.fromEntries((lista?.metricas ?? []).map((x) => [x.clave, x.unidad]))} colores={colores} /></Tarjeta>
      <Aviso tipo="nota"><strong>Modelo bayesiano:</strong> {r.bayesiano}</Aviso>
    </div>
  );
}
