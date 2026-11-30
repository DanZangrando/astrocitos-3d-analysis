"use client";

import { useCallback, useState } from "react";
import { BotonNapari, Cargando, Cifra, Tabla, Tarjeta, Titulo } from "@/components/Comunes";
import { PanelCalibrar, SelectorFuente } from "@/components/Calibrar";
import { Barras, Histograma } from "@/components/Graficos";
import { SelectorPreparado } from "@/components/Selector";
import { ControlesVista, Vista } from "@/components/Vista";
import { conFuente, fmt, prep, type Fila, type PreparadoDetalle, type Valor } from "@/lib/api";
import { useDatos, usePreparado } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

const COLORES = { "Candidato": "#c43c82", "Descartado": "#9ca3af" };
const COLUMNAS = [
  { k: "label", n: "Etiqueta", d: 0 }, { k: "nucleus_volume_um3", n: "Volumen (µm³)", d: 1 }, { k: "nucleus_sphericity", n: "Circularidad 2D" },
  { k: "shell_gfap_mean", n: "GFAP en la cáscara" }, { k: "dist_to_border_um", n: "Distancia al borde (µm)", d: 1 },
  { k: "is_near_border", n: "Cerca del borde" }, { k: "is_astrocyte_candidate", n: "Candidato" },
];

export default function Filtrado() {
  const { pasos } = useDatos();
  const [stem, elegir] = usePreparado();
  const [fuente, setFuente] = useState("oficial");
  const [calibracion, setCalibracion] = useState<string | null>(null);
  const onLista = useCallback((id: string | null) => { setCalibracion(id); setFuente(id ?? "oficial"); }, []);
  const { datos: d, error } = useJSON<PreparadoDetalle>(stem ? conFuente(prep(stem), fuente) : null);
  const { datos: n } = useJSON<{ archivo: string; filas: Fila[] }>(stem ? conFuente(`${prep(stem)}/nucleos`, fuente) : null);
  const [fondo, setFondo] = useState("gfap");
  const [capa, setCapa] = useState<string | null>("final");
  const [z, setZ] = useState<number | null>(null);
  const [valores, setValores] = useState<Record<string, Valor>>({});
  const paso = pasos?.pasos.filter((p) => p.clave === "filtrado") ?? [];
  const planos = (d?.metadatos.shape as number[] | undefined)?.[0] ?? 1;
  const filas = n?.filas ?? [];
  const cat = (f: Fila) => (f.is_astrocyte_candidate === true ? "Candidato" : "Descartado");
  const oficiales = pasos?.oficiales ?? {};
  return (
    <div>
      <Titulo sub={<>Para cada núcleo de Cellpose se mide la media de GFAP en una cáscara de {fmt(oficiales.SHELL_RADIUS_UM as number)} µm alrededor. Es candidato si supera la media del fondo (fuera de Otsu) más {fmt(oficiales.GFAP_STD_DEV_THRESHOLD as number)} desvíos y si su centro está a más de {fmt(oficiales.BORDER_FILTER_UM as number)} µm del borde. Después se descartan los núcleos de menos de {fmt(oficiales.MIN_VOLUME_UM3 as number)} µm³.</>}>
        Filtrado de núcleos de astrocitos
      </Titulo>
      <SelectorPreparado stem={stem} elegir={(s) => { elegir(s); setFuente("oficial"); }} />
      {!stem || !d ? <Cargando error={error} /> : (
        <div className="space-y-4">
          <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,28rem)] gap-4">
            <Tarjeta titulo="Máscaras" extra={<SelectorFuente fuente={fuente} setFuente={setFuente} calibracion={calibracion} />}>
              <div className="space-y-3">
                <ControlesVista fondo={fondo} setFondo={setFondo} capa={capa} setCapa={setCapa} z={z} setZ={setZ} planos={planos} capas={["cellpose", "gfap_filtrado", "final"]} disponibles={d.capas} />
                <Vista stem={stem} fondo={fondo} capa={capa} z={z} fuente={fuente} />
                <BotonNapari stem={stem} modo="3d" fuente={fuente} />
              </div>
            </Tarjeta>
            {paso.length > 0 && <PanelCalibrar pagina="filtrado" stem={stem} pasos={paso} desde="03" valores={valores} setValores={setValores} onLista={onLista} />}
          </div>
          <div className="grid lg:grid-cols-3 gap-4">
            <Tarjeta titulo="De núcleos a astrocitos">
              <Barras filas={[
                { n: "Núcleos (Cellpose)", v: d.conteos.nucleos, color: "#9ca3af" },
                { n: "Con GFAP y lejos del borde", v: d.conteos.candidatos_gfap, color: "#e25b9e" },
                { n: "Tras el volumen mínimo", v: d.conteos.finales, color: "#6b2885" },
              ]} />
              <div className="grid grid-cols-3 gap-2 mt-3">
                <Cifra etiqueta="Núcleos" n={d.conteos.nucleos ?? "—"} />
                <Cifra etiqueta="Candidatos" n={d.conteos.candidatos_gfap ?? "—"} />
                <Cifra etiqueta="Finales" n={d.conteos.finales ?? "—"} />
              </div>
            </Tarjeta>
            <Tarjeta titulo="Volumen nuclear" className="lg:col-span-1">
              <Histograma valores={filas.map((f) => ({ v: Number(f.nucleus_volume_um3), c: cat(f) }))} ejeX="Volumen del núcleo (µm³)" colores={COLORES} />
            </Tarjeta>
            <Tarjeta titulo="Circularidad 2D del núcleo">
              <Histograma valores={filas.filter((f) => f.nucleus_sphericity !== null).map((f) => ({ v: Number(f.nucleus_sphericity), c: cat(f) }))} ejeX="4π·área/perímetro² de la proyección" colores={COLORES} />
            </Tarjeta>
          </div>
          <Tarjeta titulo={`Detalle por núcleo (${n?.archivo ?? "03_nucleus_metrics.csv"})`}>
            <Tabla filas={filas} columnas={COLUMNAS} />
          </Tarjeta>
        </div>
      )}
    </div>
  );
}
