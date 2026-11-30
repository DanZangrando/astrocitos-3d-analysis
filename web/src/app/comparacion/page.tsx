"use client";

import { CheckCircle2, Download, RefreshCw } from "lucide-react";
import Link from "next/link";
import { useState } from "react";
import Markdown from "react-markdown";
import remarkGfm from "remark-gfm";
import { Aviso, Boton, Cargando, Tarjeta, Titulo } from "@/components/Comunes";
import { Dispersion, Lineas, PorAnimal, type Serie } from "@/components/Graficos";
import { fijo, intervalo, valorP, type Comparacion as Descriptiva, type Inferencia, type MetricaInferencia } from "@/lib/api";
import { useDatos } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

const GRUPOS = ["CTL", "Hypoxia"];
const DESCARGAS = [
  { h: "/api/inferencia", n: "Inferencia completa (JSON)", archivo: "inferencia.json" },
  { h: "/api/inferencia/tabla.csv", n: "Tabla principal (CSV)" },
  { h: "/api/descargas/celulas.csv", n: "Por célula (CSV)" },
  { h: "/api/descargas/preparados.csv", n: "Por preparado, medianas (CSV)" },
  { h: "/api/descargas/sholl_preparados.csv", n: "Sholl medio por preparado (CSV)" },
];
const ROTULOS: Record<string, string> = { ctl_media: "media CTL", ctl_ee: "EE CTL", hip_media: "media hipoxia", hip_ee: "EE hipoxia", cambio_pct: "%", p_welch: "p Welch", p_perm: "p perm." };

/** Decimales para mostrar: 1 desde 10, 2 por debajo (como la tabla entregada). */
const dec = (m: MetricaInferencia) => (Math.abs(m.por_grupo?.CTL?.media ?? 0) >= 10 ? 1 : 2);
const unidad = (m: MetricaInferencia) => (m.unidad ? ` ${m.unidad}` : "");

function MediaEE({ m, g }: { m: MetricaInferencia; g: string }) {
  const r = m.por_grupo?.[g];
  if (!r) return <>—</>;
  const dEE = r.ee !== null && r.ee > 0 && r.ee < 0.5 * 10 ** -dec(m) ? dec(m) + 1 : dec(m);
  return <>{fijo(r.media, dec(m))} ± {fijo(r.ee, dEE)} <span className="text-gray-500 text-xs">(n = {r.n})</span></>;
}

function Coincide({ m }: { m: MetricaInferencia }) {
  const r = m.referencia_entregada;
  if (!r) return <span className="text-gray-400">—</span>;
  if (r.coincide) return <span className="inline-flex items-center gap-1 text-emerald-800"><CheckCircle2 size={14} aria-hidden />coincide</span>;
  return (
    <span className="text-amber-900 text-xs whitespace-normal block max-w-[16rem]">
      {r.coincide_salvo_redondeo ? "Sólo redondeo: " : "Difiere: "}
      {r.difieren.map((k) => `${ROTULOS[k] ?? k} ${fijo(r.campos[k]?.entregado, 3)} → ${fijo(r.campos[k]?.recalculado, 3)}`).join("; ")}
    </span>
  );
}

const th = "text-left font-semibold px-2 py-1.5 border-b border-gray-200 align-bottom";
const td = "px-2 py-1.5 align-top whitespace-nowrap";

function TablaPrincipal({ metricas, principales }: { metricas: MetricaInferencia[]; principales: string[] }) {
  const { salud } = useDatos();
  const n = (g: string) => salud?.grupos[g]?.nombre ?? g;
  return (
    <div className="overflow-x-auto border border-gray-200 rounded-lg">
      <table className="text-sm cifras w-full">
        <thead className="bg-gray-50">
          <tr>
            <th className={th}>Métrica</th><th className={th}>{n("CTL")}<br /><span className="font-normal text-xs text-gray-600">media ± EE</span></th>
            <th className={th}>{n("Hypoxia")}<br /><span className="font-normal text-xs text-gray-600">media ± EE</span></th>
            <th className={th}>Diferencia estimada<br /><span className="font-normal text-xs text-gray-600">hipoxia − control [IC 95 %]</span></th>
            <th className={th}>%<br /><span className="font-normal text-xs text-gray-600">[IC 95 %]</span></th>
            <th className={th}>g de Hedges<br /><span className="font-normal text-xs text-gray-600">[IC 95 %]</span></th>
            <th className={th}>p Welch</th><th className={th}>p Holm</th><th className={th}>p perm.</th>
            <th className={`${th} whitespace-normal min-w-[8rem]`}>¿Coincide con lo entregado el 30/11?</th>
          </tr>
        </thead>
        <tbody>
          {metricas.map((m) => (
            <tr key={m.clave} className="border-t border-gray-100">
              <td className={`${td} whitespace-normal min-w-[11rem]`}>
                <span className="font-medium">{m.etiqueta}</span>{m.unidad && <span className="text-gray-500"> ({m.unidad})</span>}
                {principales.includes(m.clave) && <span className="block text-xs text-catedra">Principal propuesta (a posteriori, sin preregistro)</span>}
              </td>
              <td className={td}><MediaEE m={m} g="CTL" /></td>
              <td className={td}><MediaEE m={m} g="Hypoxia" /></td>
              <td className={td}>{fijo(m.welch?.estimacion, dec(m))}<span className="block text-xs text-gray-600">[{intervalo(m.welch?.ic95, dec(m))}]</span></td>
              <td className={td}>{fijo(m.welch?.porcentaje, 0)} %<span className="block text-xs text-gray-600">[{intervalo(m.welch?.porcentaje_ic95, 0)}]</span></td>
              <td className={td}>{fijo(m.hedges_g?.estimacion, 2)}<span className="block text-xs text-gray-600">[{intervalo(m.hedges_g?.ic95, 2)}]</span></td>
              <td className={td}>{valorP(m.welch?.p)}</td>
              <td className={td}>{valorP(m.welch?.p_holm)}</td>
              <td className={td}>{valorP(m.permutacion?.p)}</td>
              <td className={td}><Coincide m={m} /></td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function TablaDescriptiva({ metricas }: { metricas: MetricaInferencia[] }) {
  return (
    <div className="overflow-x-auto border border-gray-200 rounded-lg">
      <table className="text-sm cifras w-full">
        <thead className="bg-gray-50">
          <tr><th className={th}>Métrica</th><th className={th}>Control, media ± EE</th><th className={th}>Hipoxia, media ± EE</th><th className={th}>Diferencia estimada [IC 95 %]</th><th className={th}>%</th><th className={th}>g de Hedges [IC 95 %]</th></tr>
        </thead>
        <tbody>
          {metricas.map((m) => (
            <tr key={m.clave} className="border-t border-gray-100">
              <td className={`${td} whitespace-normal min-w-[11rem]`}><span className="font-medium">{m.etiqueta}</span>{m.unidad && <span className="text-gray-500"> ({m.unidad})</span>}</td>
              <td className={td}><MediaEE m={m} g="CTL" /></td>
              <td className={td}><MediaEE m={m} g="Hypoxia" /></td>
              <td className={td}>{fijo(m.welch?.estimacion, dec(m))} <span className="text-gray-600">[{intervalo(m.welch?.ic95, dec(m))}]</span></td>
              <td className={td}>{fijo(m.welch?.porcentaje, 0)} %</td>
              <td className={td}>{fijo(m.hedges_g?.estimacion, 2)} <span className="text-gray-600">[{intervalo(m.hedges_g?.ic95, 2)}]</span></td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function PorMetrica({ r, colores, nombres }: { r: Inferencia; colores: Record<string, string>; nombres: Record<string, string> }) {
  const [clave, setClave] = useState(r.metricas_principales_propuestas[0] ?? r.metricas[0]?.clave);
  const m = r.metricas.find((x) => x.clave === clave) ?? r.metricas[0];
  // Las células vienen de la tabla descriptiva; una métrica que sólo existe en la inferencia se dibuja sin ellas.
  const { datos: d } = useJSON<Descriptiva>(`/api/comparacion?metrica=${encodeURIComponent(clave)}`);
  const [verCelulas, setVerCelulas] = useState(true);
  const celulas = verCelulas && d && d.metrica.clave === clave ? d.celulas.map((c) => ({ grupo: c.grupo, valor: c.valor, etiqueta: `${c.preparado}#${c.label}` })) : [];
  return (
    <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,20rem)] gap-4">
      <div className="min-w-0">
        <label className="flex flex-col gap-1 text-sm max-w-full mb-2">
          <span className="font-medium text-gray-700">Métrica</span>
          <select value={clave} onChange={(e) => setClave(e.target.value)} className="border border-gray-300 rounded-md px-2 py-1.5 bg-white max-w-full">
            {r.metricas.map((x) => <option key={x.clave} value={x.clave}>{x.etiqueta}{x.familia_holm ? "" : " (descriptiva)"}</option>)}
          </select>
        </label>
        <label className="inline-flex items-center gap-1.5 text-xs text-gray-700 mb-1">
          <input type="checkbox" checked={verCelulas} onChange={(e) => setVerCelulas(e.target.checked)} />
          Mostrar las células (sin ellas, el eje se ajusta a los animales)
        </label>
        <PorAnimal grupos={GRUPOS} colores={colores} nombres={nombres} ejeY={`${m.etiqueta}${m.unidad ? ` (${m.unidad})` : ""}`}
          celulas={celulas} animales={m.animales} resumen={m.por_grupo} decimales={dec(m)} />
      </div>
      <div className="text-sm space-y-2 min-w-0">
        <table className="w-full cifras">
          <tbody>
            {m.animales.map((a) => (
              <tr key={a.animal} className="border-t border-gray-100"><td className="py-1 pr-2"><span className="inline-block w-2.5 h-2.5 rounded-full mr-1.5 align-middle" style={{ background: colores[a.grupo] }} aria-hidden />{a.animal}</td><td className="text-right">{fijo(a.valor, dec(m))}</td><td className="text-right text-xs text-gray-500 pl-2">{a.n_preparados} prep. · {a.n_celulas} cél.</td></tr>
            ))}
          </tbody>
        </table>
        <p>Diferencia estimada: <strong>{fijo(m.welch?.estimacion, dec(m))}{unidad(m)}</strong> [{intervalo(m.welch?.ic95, dec(m))}], {fijo(m.welch?.porcentaje, 0)} %.</p>
        <p className="text-xs text-gray-600">{m.familia_holm ? `p Welch ${valorP(m.welch?.p)} · p Holm ${valorP(m.welch?.p_holm)} · p perm. ${valorP(m.permutacion?.p)} (${m.permutacion?.n_asignaciones} asignaciones).` : "Fuera de la familia de Holm: se describe, sin p."}</p>
        <p className="text-xs text-gray-600">Barra negra: media del grupo ± EE entre animales. Las células se muestran para ver la dispersión; no son réplicas.</p>
      </div>
    </div>
  );
}

function ShollPorAnimal({ r, colores, nombres }: { r: Inferencia; colores: Record<string, string>; nombres: Record<string, string> }) {
  const s = r.sholl;
  const series: Serie[] = [];
  const porAnimal = new Map<string, { grupo: string; puntos: { x: number; y: number }[] }>();
  s.curvas_por_animal.forEach((c) => {
    if (!porAnimal.has(c.animal)) porAnimal.set(c.animal, { grupo: c.grupo, puntos: [] });
    if (c.intersections !== null) porAnimal.get(c.animal)!.puntos.push({ x: c.radius_um, y: c.intersections });
  });
  porAnimal.forEach((v, k) => series.push({ nombre: k, rotulo: k, color: colores[v.grupo], puntos: v.puntos, tenue: true, ancho: 1.4 }));
  GRUPOS.forEach((g) => {
    const filas = s.por_grupo.filter((x) => x.grupo === g && x.media !== null);
    series.push({ nombre: `${nombres[g]}: media de ${filas[0]?.n_animales ?? 0} animales (banda: mín. a máx.)`, color: colores[g], ancho: 2.5,
      puntos: filas.map((x) => ({ x: x.radius_um, y: x.media as number })),
      banda: filas.map((x) => ({ x: x.radius_um, y0: x.min ?? 0, y1: x.max ?? 0 })) });
  });
  return (
    <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,22rem)] gap-4">
      <div className="min-w-0">
        <Lineas series={series} ejeX="Radio desde el centro del núcleo (µm)" ejeY="Intersecciones (media por animal)" alto={320} />
        <p className="text-xs text-gray-600 mt-1">{s.nota}</p>
      </div>
      <div className="text-sm space-y-2 min-w-0">
        <h3 className="font-semibold">Modelo con curva aleatoria por animal</h3>
        <table className="w-full cifras text-sm">
          <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1 pr-2">Spline</th><th className="pr-2">Términos</th><th className="text-right pr-2">Wald χ²</th><th className="text-right pr-2">gl</th><th className="text-right">p perm.</th></tr></thead>
          <tbody>
            {s.modelos.flatMap((md) => [
              md.wald_grupo_total && <tr key={`${md.df_spline}t`} className="border-t border-gray-100"><td className="py-1">df {md.df_spline}</td><td>grupo (total)</td><td className="text-right pr-2">{fijo(md.wald_grupo_total.chi2, 2)}</td><td className="text-right pr-2">{md.wald_grupo_total.gl}</td><td className="text-right">{valorP(md.wald_grupo_total.p_perm)}</td></tr>,
              md.wald_interaccion && <tr key={`${md.df_spline}i`} className="border-t border-gray-100"><td className="py-1">df {md.df_spline}</td><td>forma (interacción)</td><td className="text-right pr-2">{fijo(md.wald_interaccion.chi2, 2)}</td><td className="text-right pr-2">{md.wald_interaccion.gl}</td><td className="text-right">{valorP(md.wald_interaccion.p_perm)}</td></tr>,
            ])}
          </tbody>
        </table>
        <p className="text-xs text-gray-600">df 4 es el principal y df 3 la sensibilidad. El p es por permutación de las etiquetas entre los 7 animales (35 asignaciones). El p asintótico del Wald no se usa: con 7 animales no es confiable.</p>
        {s.modelos.some((md) => md.advertencias.length || md.error) && <Aviso tipo="nota">{s.modelos.map((md) => [md.error, ...md.advertencias].filter(Boolean).map((t, i) => <span key={`${md.df_spline}${i}`} className="block">df {md.df_spline}: {t}</span>))}</Aviso>}
        {s.referencia_entregada && <p className="text-xs">Entregado el 30/11: p perm. {valorP(s.referencia_entregada.p_perm)} · {s.referencia_entregada.coincide ? "coincide" : `recalculado ${valorP(s.referencia_entregada.recalculado)}`}.</p>}
      </div>
    </div>
  );
}

function SeccionPCA({ r, colores, etiquetas }: { r: Inferencia; colores: Record<string, string>; etiquetas: Record<string, string> }) {
  const p = r.pca;
  if (p.error) return <Aviso tipo="nota">{p.error}</Aviso>;
  const v = p.varianza_explicada;
  return (
    <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,22rem)] gap-4">
      <div className="min-w-0">
        <Dispersion colores={colores} ejeX={`PC1 (${fijo((v[0] ?? 0) * 100, 1)} %)`} ejeY={`PC2 (${fijo((v[1] ?? 0) * 100, 1)} %)`}
          fondo={p.preparados.map((x) => ({ x: x.PC1 ?? NaN, y: x.PC2 ?? NaN, grupo: x.grupo }))}
          puntos={p.animales.map((x) => ({ x: x.PC1 ?? NaN, y: x.PC2 ?? NaN, grupo: x.grupo, nombre: x.animal }))} />
        <p className="text-xs text-gray-600 mt-1">{p.nota}</p>
      </div>
      <div className="text-sm space-y-2 min-w-0">
        <h3 className="font-semibold">Cargas</h3>
        <table className="w-full cifras">
          <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1">Variable</th>{Object.keys(p.cargas).map((k) => <th key={k} className="text-right">{k}</th>)}</tr></thead>
          <tbody>{p.variables.map((x) => <tr key={x} className="border-t border-gray-100"><td className="py-1 pr-2">{etiquetas[x] ?? x}</td>{Object.keys(p.cargas).map((k) => <td key={k} className="text-right">{fijo(p.cargas[k][x], 2)}</td>)}</tr>)}</tbody>
        </table>
        {p.hotelling && <p>T² de Hotelling {fijo(p.hotelling.t2, 2)}, p perm. {valorP(p.hotelling.p_perm)} ({p.hotelling.n_asignaciones} asignaciones){p.hotelling.referencia_entregada ? ` · entregado ${valorP(p.hotelling.referencia_entregada.p_perm)}, ${p.hotelling.referencia_entregada.coincide ? "coincide" : "difiere"}` : ""}.</p>}
      </div>
    </div>
  );
}

function Sensibilidad({ metricas }: { metricas: MetricaInferencia[] }) {
  return (
    <div className="space-y-4">
      <div>
        <h3 className="font-semibold text-sm mb-1">Mediana por preparado, después media por animal</h3>
        <div className="overflow-x-auto border border-gray-200 rounded-lg">
          <table className="text-sm cifras w-full">
            <thead className="bg-gray-50"><tr><th className={th}>Métrica</th><th className={th}>Diferencia estimada [IC 95 %]</th><th className={th}>g [IC 95 %]</th><th className={th}>p Welch</th><th className={th}>p perm.</th></tr></thead>
            <tbody>{metricas.map((m) => { const s = m.sensibilidad_mediana_preparado; return (
              <tr key={m.clave} className="border-t border-gray-100"><td className={`${td} whitespace-normal`}>{m.etiqueta}</td>
                {s?.error ? <td className={td} colSpan={4}>{s.error}</td> : <>
                  <td className={td}>{fijo(s?.welch?.estimacion, dec(m))} [{intervalo(s?.welch?.ic95, dec(m))}]</td>
                  <td className={td}>{fijo(s?.hedges_g?.estimacion, 2)} [{intervalo(s?.hedges_g?.ic95, 2)}]</td>
                  <td className={td}>{valorP(s?.welch?.p)}</td><td className={td}>{valorP(s?.permutacion?.p)}</td></>}
              </tr>); })}</tbody>
          </table>
        </div>
      </div>
      <div>
        <h3 className="font-semibold text-sm mb-1">Modelo mixto por célula con tanda (y ~ grupo + tanda; animal y preparado aleatorios)</h3>
        <div className="overflow-x-auto border border-gray-200 rounded-lg">
          <table className="text-sm cifras w-full">
            <thead className="bg-gray-50"><tr><th className={th}>Métrica</th><th className={th}>Diferencia estimada [IC 95 %]</th><th className={th}>p (t, gl 5)</th><th className={th}>ICC animal</th><th className={th}>Ajuste</th></tr></thead>
            <tbody>{metricas.map((m) => { const s = m.sensibilidad_mixto_tanda; if (!s) return null; return (
              <tr key={m.clave} className="border-t border-gray-100"><td className={`${td} whitespace-normal`}>{m.etiqueta}</td>
                <td className={td}>{fijo(s.diferencia?.estimacion, dec(m))} [{intervalo(s.diferencia?.ic95, dec(m))}]</td>
                <td className={td}>{valorP(s.diferencia?.p)}</td><td className={td}>{fijo(s.icc_animal, 3)}</td>
                <td className={`${td} whitespace-normal text-xs min-w-[14rem]`}>{s.error ?? (s.convergio ? `convergió (${s.optimizador})` : "no convergió")}{s.advertencias.length > 0 && <span className="block text-amber-900">{s.advertencias.join(" · ")}</span>}</td>
              </tr>); })}</tbody>
          </table>
        </div>
      </div>
    </div>
  );
}

export default function Comparacion() {
  const { salud } = useDatos();
  const [version, setVersion] = useState(0);
  const [recalcular, setRecalcular] = useState(false);
  const { datos: r, error, cargando } = useJSON<Inferencia>(`/api/inferencia${recalcular ? "?recalcular=true" : ""}`, version);
  const [textoMetodos, setTextoMetodos] = useState<string | null>(null);
  const colores = Object.fromEntries(GRUPOS.map((g) => [g, salud?.grupos[g]?.color ?? "#6b7280"]));
  const nombres = Object.fromEntries(GRUPOS.map((g) => [g, salud?.grupos[g]?.nombre ?? g]));

  const verMetodos = async (abierto: boolean) => {
    if (!abierto || textoMetodos !== null) return;
    try {
      const res = await fetch("/api/documentos/metodos");
      setTextoMetodos(res.ok ? await res.text() : `No se pudo leer el texto de métodos (${res.status}).`);
    } catch {
      setTextoMetodos("No se pudo leer el texto de métodos.");
    }
  };

  if (!r) return <div><Titulo>Comparación entre grupos</Titulo><Cargando error={error} /></div>;
  // Las principales propuestas primero; el resto en el orden de la familia.
  const familia = r.familia_holm.metricas.map((k) => r.metricas.find((m) => m.clave === k)).filter((m): m is MetricaInferencia => Boolean(m))
    .sort((a, b) => Number(r.metricas_principales_propuestas.includes(b.clave)) - Number(r.metricas_principales_propuestas.includes(a.clave)));
  const otras = r.metricas.filter((m) => !m.familia_holm);
  const etiquetas = Object.fromEntries(r.metricas.map((m) => [m.clave, m.etiqueta]));
  const d = r.diseno;
  const proc = r.procedencia;
  return (
    <div className="space-y-4">
      <Titulo sub={<>Inferencia con el <strong>animal</strong> como unidad experimental: cada carpeta de <code>data/raw</code> es un animal. Se informan diferencias estimadas con su intervalo; con 4 contra 3 animales, que un intervalo incluya el 0 quiere decir que los grupos no se distinguen con estos datos, no que sean iguales.</>}>
        Comparación entre grupos
      </Titulo>

      <div className="grid lg:grid-cols-[minmax(0,22rem)_minmax(0,1fr)] gap-4">
        <Tarjeta titulo="Diseño">
          <table className="w-full text-sm cifras">
            <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1">n</th>{GRUPOS.map((g) => <th key={g} className="text-right" style={{ color: colores[g] }}>{nombres[g]}</th>)}</tr></thead>
            <tbody>{(["animales", "preparados", "celulas"] as const).map((k) => <tr key={k} className="border-t border-gray-100"><td className="py-1">{{ animales: "Animales", preparados: "Preparados", celulas: "Células" }[k]}</td>{GRUPOS.map((g) => <td key={g} className="text-right">{d.n[g]?.[k]}</td>)}</tr>)}</tbody>
          </table>
          <p className="text-xs text-gray-600 mt-2">{d.definicion} Valor por animal: {d.agregacion}.</p>
          <details className="mt-2 text-sm">
            <summary className="cursor-pointer text-acento">Animales y tandas</summary>
            <table className="w-full cifras text-xs mt-1"><tbody>
              {d.animales.map((a) => <tr key={a.animal} className="border-t border-gray-100"><td className="py-1 pr-2">{a.animal}</td><td className="text-right pr-2">{a.n_preparados} prep.</td><td className="text-right pr-2">{a.n_celulas} cél.</td><td>{Object.entries(a.preparados_por_tanda).map(([t, n]) => `${t}: ${n}`).join(" · ")}</td></tr>)}
            </tbody></table>
          </details>
        </Tarjeta>
        <Tarjeta titulo="Antes de leer las cifras">
          <ul className="list-disc ml-5 text-sm space-y-1">{r.avisos.map((a, i) => <li key={i}>{a}</li>)}</ul>
          <div className="mt-3 flex flex-wrap items-center gap-x-4 gap-y-2 text-xs text-gray-600">
            <span>Calculado el {new Date(proc.fecha).toLocaleString("es-UY", { day: "numeric", month: "short", year: "numeric", hour: "2-digit", minute: "2-digit", hourCycle: "h23" })}</span>
            <span>Commit <code>{proc.commit?.slice(0, 12) ?? "—"}{proc.commit?.endsWith("+cambios") ? "+cambios" : ""}</code></span>
            <span title={proc.huella_entradas}>Huella de entradas <code>{proc.huella_entradas.slice(0, 12)}</code></span>
            <span>Cálculo v{proc.version_inferencia}</span>
            <Boton secundario disabled={cargando} onClick={() => { setRecalcular(true); setVersion((v) => v + 1); }}><RefreshCw size={14} aria-hidden className={cargando ? "animate-spin" : ""} />Recalcular</Boton>
          </div>
        </Tarjeta>
      </div>

      <Tarjeta titulo={`Las ${familia.length} métricas de la familia de Holm`}>
        <TablaPrincipal metricas={familia} principales={r.metricas_principales_propuestas} />
        <p className="text-xs text-gray-600 mt-2">
          Medias entre animales (n = animales) ± error estándar. p Welch: t de Welch sobre los animales. p Holm: ajustado sobre estas {familia.length} métricas.
          p perm.: permutación exacta de las etiquetas entre animales; con 4 contra 3 el menor p posible es {valorP(r.potencia?.p_minimo_permutacion)}.
          La última columna compara con la tabla entregada el {r.referencia_entregada.fecha} ({r.referencia_entregada.fuente}).
          {r.familia_holm.referencia_entregada.coincide ? ` El p de Holm entregado (${valorP(r.familia_holm.referencia_entregada.p_holm_todas)} en todas) coincide.` : ""}
        </p>
      </Tarjeta>

      <p className="text-sm">¿Y las {fijo((d.n.CTL?.celulas ?? 0) + (d.n.Hypoxia?.celulas ?? 0), 0)} células? Qué se puede aprender de ellas sin tomarlas como réplicas, en <Link href="/celulas/" className="text-acento underline">Células</Link>.</p>

      {otras.length > 0 && (
        <Tarjeta titulo="Otras métricas (descriptivas, fuera de la familia)">
          <TablaDescriptiva metricas={otras} />
          <p className="text-xs text-gray-600 mt-2">No se probaron como hipótesis: se informan la diferencia estimada y su intervalo, sin p.</p>
        </Tarjeta>
      )}

      <Tarjeta titulo="Un punto por animal"><PorMetrica r={r} colores={colores} nombres={nombres} /></Tarjeta>

      <Tarjeta titulo="Curvas de Sholl por animal"><ShollPorAnimal r={r} colores={colores} nombres={nombres} /></Tarjeta>

      <Tarjeta titulo="Componentes principales (descriptivo)"><SeccionPCA r={r} colores={colores} etiquetas={etiquetas} /></Tarjeta>

      {r.potencia && (
        <Tarjeta titulo="Potencia">
          <div className="grid md:grid-cols-2 gap-4 text-sm">
            <div className="space-y-2">
              <p>Con {r.potencia.n.CTL} contra {r.potencia.n.Hypoxia} animales, una t bilateral con α = {fijo(r.potencia.alfa, 2)} tiene {fijo(r.potencia.potencia_objetivo * 100, 0)} % de potencia sólo para efectos de al menos <strong>d = {fijo(r.potencia.d_minimo_detectable, 2)}</strong> desvíos estándar entre animales.</p>
              <table className="cifras"><thead className="text-xs text-gray-600 text-left"><tr><th className="pr-4 py-1">Efecto (d)</th><th className="text-right">Potencia</th></tr></thead>
                <tbody>{Object.entries(r.potencia.potencia_para_d).map(([k, v]) => <tr key={k} className="border-t border-gray-100"><td className="py-1 pr-4">{k.replace(".", ",")}</td><td className="text-right">{fijo((v ?? 0) * 100, 0)} %</td></tr>)}</tbody></table>
              <p className="text-xs text-gray-600">{r.potencia.nota}</p>
            </div>
            <div>
              <table className="w-full cifras text-sm"><thead className="text-xs text-gray-600 text-left"><tr><th className="py-1">Métrica</th><th className="text-right">g observado</th><th className="text-right">Animales por grupo para 80 %</th></tr></thead>
                <tbody>{familia.map((m) => <tr key={m.clave} className="border-t border-gray-100"><td className="py-1 pr-2">{m.etiqueta}</td><td className="text-right">{fijo(m.hedges_g?.estimacion, 2)}</td><td className="text-right">{m.potencia?.n_por_grupo_para_80 ?? "—"}</td></tr>)}</tbody></table>
              <p className="text-xs text-gray-600 mt-1">El n necesario supone que el efecto real es el estimado, que con 7 animales es muy incierto.</p>
            </div>
          </div>
        </Tarjeta>
      )}

      <Tarjeta>
        <details>
          <summary className="cursor-pointer font-semibold titulo text-[0.95rem]">Sensibilidad: otra agregación por animal y modelo mixto con tanda</summary>
          <div className="mt-3"><Sensibilidad metricas={familia} /></div>
        </details>
      </Tarjeta>

      <Tarjeta>
        <details onToggle={(e) => verMetodos((e.target as HTMLDetailsElement).open)}>
          <summary className="cursor-pointer font-semibold titulo text-[0.95rem]">Métodos estadísticos (texto para el informe)</summary>
          <div className="mt-3 doc">{textoMetodos === null ? <Cargando /> : <Markdown remarkPlugins={[remarkGfm]}>{textoMetodos}</Markdown>}</div>
          <p className="text-xs text-gray-600 mt-2">Se lee de <code>docs/estadistica/metodos.md</code>, el mismo archivo del repositorio.</p>
        </details>
      </Tarjeta>

      <Tarjeta titulo="Descargas">
        <ul className="flex flex-wrap gap-2">
          {DESCARGAS.map((x) => (
            <li key={x.h}><a href={x.h} download={x.archivo ?? true} className="inline-flex items-center gap-1.5 rounded-md border border-gray-300 px-3 py-1.5 text-sm hover:bg-gray-50"><Download size={14} aria-hidden />{x.n}</a></li>
          ))}
        </ul>
        <p className="text-xs text-gray-600 mt-2">Todo sale de <code>data/processed</code> ({proc.entradas.map((e, i) => <span key={e}>{i ? ", " : ""}<code>{e}</code></span>)}) por <code>astrocitos.inferencia</code>; no se reprocesó ninguna imagen.</p>
      </Tarjeta>
    </div>
  );
}
