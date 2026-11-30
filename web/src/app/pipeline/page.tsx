"use client";

import Link from "next/link";
import { Aviso, Cargando, Tarjeta, Titulo } from "@/components/Comunes";
import type { Pipeline as Datos } from "@/lib/api";
import { useJSON } from "@/lib/usar";

const TIPO: Record<string, string> = { imagen: "bg-sky-50 text-sky-900", canal: "bg-green-50 text-green-900", mascara: "bg-pink-50 text-pink-900", dato: "bg-gray-100 text-gray-800", preproceso: "bg-amber-50 text-amber-900", herramienta: "bg-purple-50 text-purple-900" };

function Ref({ r }: { r: { id: string; label: string; type: string } }) {
  return <span className={`inline-block text-xs rounded px-1.5 py-0.5 mr-1 mb-1 ${TIPO[r.type] ?? "bg-gray-100"}`} title={r.type}>{r.label}</span>;
}

/** Generada de pipeline.yaml: cambia sola cuando cambia el archivo. */
export default function Pipeline() {
  const { datos: d, error } = useJSON<Datos>("/api/pipeline");
  if (!d) return <Cargando error={error} />;
  if (!d.disponible) return (<div><Titulo>Pipeline</Titulo><Aviso tipo="aviso">{d.aviso}</Aviso></div>);
  return (
    <div className="space-y-4">
      <Titulo sub={<>Generada de <code>pipeline.yaml</code>. Qué recibe y entrega cada herramienta, sus parámetros, quién la revisa, su control y dónde se ve en esta app.</>}>
        {d.titulo ?? "Pipeline"}
      </Titulo>
      <div className="grid lg:grid-cols-2 gap-4">
        <Tarjeta titulo="Pregunta"><p className="text-sm text-gray-700">{d.pregunta}</p></Tarjeta>
        <Tarjeta titulo="Muestra y réplicas"><p className="text-sm text-gray-700">{d.muestra}</p><p className="text-sm text-gray-700 mt-2">{d.replicas}</p></Tarjeta>
      </div>
      {d.grupos.length > 0 && (
        <Tarjeta titulo="Carpetas">
          <div className="overflow-x-auto">
            <table className="text-sm w-full cifras">
              <thead className="text-xs text-gray-600 text-left"><tr><th className="py-1 pr-3">Carpeta</th><th className="pr-3">Condición</th><th className="pr-3">Preparados</th><th>Uso</th></tr></thead>
              <tbody>{d.grupos.map((g, i) => <tr key={i} className="border-t border-gray-100"><td className="py-1 pr-3 whitespace-nowrap">{String(g.group ?? "")}</td><td className="pr-3">{String(g.condition ?? "")}</td><td className="pr-3">{String(g.preparados ?? "")}</td><td className="text-gray-700">{String(g.use ?? "")}</td></tr>)}</tbody>
            </table>
          </div>
        </Tarjeta>
      )}
      {d.metadatos && <Aviso tipo="nota"><strong>Metadatos ({String(d.metadatos.authority ?? "")}):</strong> {String(d.metadatos.observed ?? d.metadatos.source ?? "")}</Aviso>}
      <Tarjeta titulo="Pasos, en orden de dependencias">
        <ol className="space-y-0">
          {d.pasos.map((p, i) => {
            const sinControl = (p.control?.status as string | undefined) ?? "sin dato";
            return (
              <li key={p.id} className="grid md:grid-cols-[2.5rem_minmax(0,1fr)] gap-x-3 py-4 border-t border-gray-100 first:border-0 first:pt-0">
                <span className="text-xs font-semibold text-catedra cifras pt-1">{String(i + 1).padStart(2, "0")}</span>
                <div className="min-w-0 space-y-2">
                  <div className="flex flex-wrap items-center gap-2">
                    <h3 className="font-semibold titulo">{p.label}</h3>
                    <span className={`text-xs rounded-full px-2 py-0.5 ${sinControl === "sin control" ? "bg-amber-50 text-amber-900" : "bg-emerald-50 text-emerald-900"}`}>{sinControl}</span>
                    {p.agent && <span className="text-xs text-gray-600">agente {p.agent}</span>}
                  </div>
                  <p className="text-sm text-gray-700">{p.detail}</p>
                  <div className="grid sm:grid-cols-2 gap-2 text-sm">
                    <div><span className="text-xs text-gray-600 block">Recibe</span>{p.recibe.map((r) => <Ref key={r.id} r={r} />)}</div>
                    <div><span className="text-xs text-gray-600 block">Entrega</span>{p.entrega.map((r) => <Ref key={r.id} r={r} />)}</div>
                  </div>
                  {p.params.length > 0 && <div className="text-sm"><span className="text-xs text-gray-600">Parámetros:</span> {p.params.join(" · ")}</div>}
                  {typeof p.control?.detail === "string" && <p className="text-xs text-gray-600"><strong>Control:</strong> {p.control.detail}</p>}
                  <p className="text-xs">
                    {p.app ? (p.app.pagina ? <><strong>En la app:</strong> <Link className="text-acento hover:underline" href={p.app.pagina}>{p.app.nota}</Link></> : <><strong>En la app:</strong> {p.app.nota}</>) : <span className="text-amber-800">Sin página en la app.</span>}
                  </p>
                </div>
              </li>
            );
          })}
        </ol>
      </Tarjeta>
      {d.medidas.length > 0 && (
        <Tarjeta titulo="Medidas">
          <ul className="text-sm space-y-1">{d.medidas.map((x, i) => <li key={i}><strong>{String(x.name)}:</strong> <span className="text-gray-700">{String(x.description ?? "")}</span></li>)}</ul>
        </Tarjeta>
      )}
      {d.controles_faltantes.length > 0 && (
        <Tarjeta titulo="Controles que faltan">
          <ul className="list-disc ml-5 text-sm space-y-1">{d.controles_faltantes.map((x, i) => <li key={i}>{x}</li>)}</ul>
        </Tarjeta>
      )}
    </div>
  );
}
