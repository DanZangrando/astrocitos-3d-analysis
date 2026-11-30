"use client";

import Link from "next/link";
import { Aviso, Cargando, Grupo, Sello, Tarjeta, Titulo } from "@/components/Comunes";
import { useDatos } from "@/lib/contexto";

const PASOS = [
  { n: "Calibración", h: "/calibracion/", d: "Escala física (µm por vóxel), canales DAPI y GFAP, y control visual de la imagen cruda." },
  { n: "Núcleos", h: "/nucleos/", d: "Umbral de Otsu sobre DAPI y segmentación 3D de núcleos con Cellpose." },
  { n: "Filtrado", h: "/filtrado/", d: "Núcleos de astrocitos: GFAP en una cáscara perinuclear, distancia al borde y volumen." },
  { n: "Esqueleto y Sholl", h: "/esqueleto/", d: "Proyección 2D, territorios de Voronoi, esqueleto de GFAP, topología con Skan y Sholl." },
  { n: "Preparado", h: "/preparado/", d: "Todas las máscaras de un preparado sobre el mismo campo, sus tablas y Napari." },
  { n: "Comparación", h: "/comparacion/", d: "Descripción por célula, preparado y carpeta, sin pruebas de hipótesis." },
];

const MARCADORES = [
  ["Radio crítico (Sholl)", "Radio del máximo de intersecciones muestreado: extensión espacial de la arborización.", "Sholl"],
  ["Índice de ramificación", "Ramas sobre uniones: complejidad topológica.", "Topología"],
  ["Longitud total del esqueleto", "Suma de las ramas: territorio explorado.", "Topología"],
  ["Terminaciones", "Extremos de las ramas.", "Topología"],
];

export default function Inicio() {
  const { preparados, salud, pasos } = useDatos();
  const hechos = (k: "otsu" | "nucleos" | "filtrado" | "final" | "esqueleto_sholl") => preparados.filter((p) => p.estado[k]).length;
  return (
    <div className="space-y-6">
      <Titulo sub="Segmentación de astrocitos GFAP+ en imágenes confocales y descripción de su morfología en hipoxia y en control. Cada paso se puede calibrar sobre un preparado y comprobar en sus máscaras antes de mirar la comparación.">
        Morfología de astrocitos GFAP+
      </Titulo>

      {salud && (!salud.cellpose || !salud.napari) && (
        <Aviso tipo="aviso">
          {!salud.cellpose && <span><strong>Cellpose no está instalado:</strong> los pasos 01 y 02 no se pueden correr en este entorno (los demás sí). </span>}
          {!salud.napari && <span><strong>Napari no está instalado:</strong> los botones para abrir en 3D no funcionan.</span>}
        </Aviso>
      )}

      <div className="grid sm:grid-cols-2 lg:grid-cols-3 gap-3">
        {PASOS.map((p, i) => (
          <Link key={p.h} href={p.h} className="block border border-gray-200 rounded-xl p-4 shadow-sm hover:shadow-md transition-shadow bg-white">
            <span className="text-xs font-semibold text-catedra cifras">{String(i + 1).padStart(2, "0")}</span>
            <h2 className="font-semibold titulo">{p.n}</h2>
            <p className="text-sm text-gray-600 mt-1">{p.d}</p>
          </Link>
        ))}
      </div>

      <div className="grid lg:grid-cols-2 gap-4">
        <Tarjeta titulo="Biomarcadores que se describen">
          <table className="text-sm w-full">
            <tbody>
              {MARCADORES.map(([n, d, t]) => (
                <tr key={n} className="border-t border-gray-100 first:border-0 align-top">
                  <td className="py-1.5 pr-3 font-medium">{n}</td>
                  <td className="py-1.5 pr-3 text-gray-700">{d}</td>
                  <td className="py-1.5 text-xs text-gray-500">{t}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-xs text-gray-600 mt-2">La comparación entre grupos es descriptiva: la unidad experimental (animal o camada) está en revisión.</p>
        </Tarjeta>
        <Tarjeta titulo="Corrida oficial">
          {!preparados.length ? <Cargando /> : (
            <ul className="text-sm space-y-1 cifras">
              <li>{preparados.length} preparados en <code>data/raw</code>, en {new Set(preparados.map((p) => p.carpeta)).size} carpetas.</li>
              <li>Otsu: {hechos("otsu")} · Cellpose: {hechos("nucleos")} · Filtrado: {hechos("filtrado")} · Esqueleto y Sholl: {hechos("esqueleto_sholl")}</li>
              <li className="text-gray-600">Resultados en <code>data/processed/&lt;preparado&gt;/</code>, con los parámetros de <code>{pasos?.archivo ?? "config/parametros.json"}</code>.</li>
            </ul>
          )}
        </Tarjeta>
      </div>

      <Tarjeta titulo="Estado por preparado">
        {!preparados.length ? <Cargando /> : (
          <div className="overflow-x-auto">
            <table className="text-sm w-full">
              <thead className="text-left text-gray-600 text-xs">
                <tr><th className="py-1.5 pr-3">Preparado</th><th className="pr-3">Grupo</th><th className="pr-3">Carpeta</th><th className="pr-3">01 Otsu</th><th className="pr-3">02 Cellpose</th><th className="pr-3">03 Filtrado</th><th>04 Esqueleto y Sholl</th></tr>
              </thead>
              <tbody>
                {preparados.map((p) => (
                  <tr key={p.stem} className="border-t border-gray-100">
                    <td className="py-1.5 pr-3"><Link className="text-acento hover:underline" href={`/preparado/?p=${encodeURIComponent(p.stem)}`}>{p.stem}</Link></td>
                    <td className="pr-3"><Grupo grupo={p.grupo} /></td>
                    <td className="pr-3 whitespace-nowrap">{p.carpeta}</td>
                    <td className="pr-3"><Sello ok={p.estado.otsu} /></td>
                    <td className="pr-3"><Sello ok={p.estado.nucleos} /></td>
                    <td className="pr-3"><Sello ok={p.estado.filtrado} /></td>
                    <td><Sello ok={p.estado.esqueleto_sholl} /></td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        )}
      </Tarjeta>
    </div>
  );
}
