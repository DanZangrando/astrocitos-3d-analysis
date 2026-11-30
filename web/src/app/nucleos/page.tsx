"use client";

import { useCallback, useState } from "react";
import { BotonNapari, Cargando, Cifra, Tarjeta, Titulo } from "@/components/Comunes";
import { PanelCalibrar, SelectorFuente } from "@/components/Calibrar";
import { SelectorPreparado } from "@/components/Selector";
import { ControlesVista, Vista } from "@/components/Vista";
import { conFuente, prep, type PreparadoDetalle, type Valor } from "@/lib/api";
import { useDatos, usePreparado } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

export default function Nucleos() {
  const { pasos } = useDatos();
  const [stem, elegir] = usePreparado();
  const [fuente, setFuente] = useState("oficial");
  const [calibracion, setCalibracion] = useState<string | null>(null);
  const onLista = useCallback((id: string | null) => { setCalibracion(id); if (id) setFuente(id); else setFuente("oficial"); }, []);
  const { datos: d, error } = useJSON<PreparadoDetalle>(stem ? conFuente(prep(stem), fuente) : null);
  const [fondo, setFondo] = useState("dapi");
  const [capa, setCapa] = useState<string | null>("cellpose");
  const [z, setZ] = useState<number | null>(5);
  const [valores, setValores] = useState<Record<string, Valor>>({});
  const pasosPagina = pasos?.pasos.filter((p) => p.clave === "otsu" || p.clave === "cellpose") ?? [];
  const planos = (d?.metadatos.shape as number[] | undefined)?.[0] ?? 1;
  return (
    <div>
      <Titulo sub="Paso 01: umbral de Otsu global sobre el volumen DAPI. Paso 02: Cellpose 3D sobre DAPI, con lo que queda fuera de Otsu en cero. Cada núcleo es una etiqueta.">
        Umbral de Otsu y núcleos con Cellpose
      </Titulo>
      <SelectorPreparado stem={stem} elegir={(s) => { elegir(s); setFuente("oficial"); }} />
      {!stem || !d ? <Cargando error={error} /> : (
        <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,28rem)] gap-4">
          <div className="space-y-4 min-w-0">
            <Tarjeta titulo="Máscaras" extra={<SelectorFuente fuente={fuente} setFuente={setFuente} calibracion={calibracion} />}>
              <div className="space-y-3">
                <ControlesVista fondo={fondo} setFondo={setFondo} capa={capa} setCapa={setCapa} z={z} setZ={setZ} planos={planos} capas={["otsu", "cellpose"]} disponibles={d.capas} />
                <Vista stem={stem} fondo={fondo} capa={capa} z={z} fuente={fuente} />
                <div className="flex flex-wrap gap-2"><BotonNapari stem={stem} modo="3d" fuente={fuente} /></div>
              </div>
            </Tarjeta>
            <div className="grid grid-cols-2 sm:grid-cols-3 gap-2">
              <Cifra etiqueta="Núcleos de Cellpose" n={d.conteos.nucleos ?? "—"} ayuda="Filas de 03_nucleus_metrics.csv: el paso 03 mide cada núcleo de Cellpose" />
              <Cifra etiqueta="Otsu" n={d.estado.otsu ? "hecho" : "falta"} />
              <Cifra etiqueta="Cellpose" n={d.estado.nucleos ? "hecho" : "falta"} />
            </div>
            <p className="text-xs text-gray-600">Mirando <code>{d.salida}</code>.</p>
          </div>
          {pasosPagina.length > 0 && <PanelCalibrar pagina="nucleos" stem={stem} pasos={pasosPagina} desde="01" valores={valores} setValores={setValores} onLista={onLista} />}
        </div>
      )}
    </div>
  );
}
