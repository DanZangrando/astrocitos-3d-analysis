"use client";

import { useCallback, useState } from "react";
import { Aviso, BotonNapari, Cargando, Cifra, Tarjeta, Titulo } from "@/components/Comunes";
import { PanelCalibrar, SelectorFuente } from "@/components/Calibrar";
import { CurvasSholl, TablasEsqueleto, type DatosEsqueleto } from "@/components/Esqueleto";
import { SelectorPreparado } from "@/components/Selector";
import { ControlesVista, Vista } from "@/components/Vista";
import { conFuente, prep, type PreparadoDetalle, type Valor } from "@/lib/api";
import { useDatos, usePreparado } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

export default function Esqueleto() {
  const { pasos } = useDatos();
  const [stem, elegir] = usePreparado();
  const [fuente, setFuente] = useState("oficial");
  const [calibracion, setCalibracion] = useState<string | null>(null);
  const onLista = useCallback((id: string | null) => { setCalibracion(id); setFuente(id ?? "oficial"); }, []);
  const { datos: d, error } = useJSON<PreparadoDetalle>(stem ? conFuente(prep(stem), fuente) : null);
  const { datos: e } = useJSON<DatosEsqueleto>(stem ? conFuente(`${prep(stem)}/esqueleto`, fuente) : null);
  const [fondo, setFondo] = useState("gfap_2d");
  const [capa, setCapa] = useState<string | null>("esqueleto");
  const [z, setZ] = useState<number | null>(null);
  const [valores, setValores] = useState<Record<string, Valor>>({});
  const paso = pasos?.pasos.filter((p) => p.clave === "esqueleto") ?? [];
  const sinEfecto = pasos?.sin_efecto ?? {};
  const planos = (d?.metadatos.shape as number[] | undefined)?.[0] ?? 1;
  return (
    <div>
      <Titulo sub="La máscara final y GFAP se proyectan a 2D. El campo se reparte en territorios de Voronoi alrededor de cada núcleo, recortados a un radio máximo. En cada territorio se umbraliza GFAP con Otsu, se esqueletiza, se conserva lo conectado al núcleo, se mide la topología con Skan y se cuentan los cruces de Sholl.">
        Esqueleto y Sholl 2D
      </Titulo>
      <SelectorPreparado stem={stem} elegir={(s) => { elegir(s); setFuente("oficial"); }} />
      {!stem || !d ? <Cargando error={error} /> : (
        <div className="space-y-4">
          <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,28rem)] gap-4">
            <Tarjeta titulo="Proyección y esqueleto" extra={<SelectorFuente fuente={fuente} setFuente={setFuente} calibracion={calibracion} />}>
              <div className="space-y-3">
                <ControlesVista fondo={fondo} setFondo={setFondo} capa={capa} setCapa={setCapa} z={z} setZ={setZ} planos={planos} capas={["final_2d", "esqueleto"]} disponibles={d.capas} />
                <Vista stem={stem} fondo={fondo} capa={capa} z={z} fuente={fuente} />
                <BotonNapari stem={stem} modo="2d" fuente={fuente} />
              </div>
            </Tarjeta>
            <div className="space-y-4">
              {paso.length > 0 && <PanelCalibrar pagina="esqueleto" stem={stem} pasos={paso} desde="04" valores={valores} setValores={setValores} onLista={onLista} />}
              <Aviso tipo="nota">
                <strong>Parámetros que la app anterior mostraba y el cálculo no usa:</strong>
                <ul className="list-disc ml-4 mt-1">{Object.entries(sinEfecto).filter(([k]) => k === "NUCLEUS_CONTACT_RADIUS_UM" || k === "PRUNING_MIN_VOXELS").map(([k, t]) => <li key={k}><code>{k}</code>: {t}</li>)}</ul>
              </Aviso>
            </div>
          </div>
          <div className="grid grid-cols-2 sm:grid-cols-4 gap-2">
            <Cifra etiqueta="Astrocitos finales" n={d.conteos.finales ?? "—"} />
            <Cifra etiqueta="Con esqueleto" n={d.conteos.esqueletos ?? "—"} />
            <Cifra etiqueta="Con Sholl" n={d.conteos.sholl ?? "—"} />
            <Cifra etiqueta="Salida" n={<span className="text-xs font-normal break-all">{d.salida}</span>} />
          </div>
          {e && (
            <>
              <Tarjeta titulo={`Perfiles de Sholl por célula (${e.archivos.sholl_curves})`}><CurvasSholl filas={e.sholl} /></Tarjeta>
              <Tarjeta titulo="Tablas"><TablasEsqueleto e={e} /></Tarjeta>
            </>
          )}
        </div>
      )}
    </div>
  );
}
