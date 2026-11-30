"use client";

import { Fragment, useState } from "react";
import { Save } from "lucide-react";
import { Aviso, Boton, BotonNapari, Cargando, Tarjeta, Titulo } from "@/components/Comunes";
import { Parametros } from "@/components/Calibrar";
import { SelectorPreparado } from "@/components/Selector";
import { ControlesVista, Vista } from "@/components/Vista";
import { enviar, fmt, prep, type PreparadoDetalle, type Valor } from "@/lib/api";
import { useDatos, usePreparado } from "@/lib/contexto";
import { useJSON } from "@/lib/usar";

type Voxel = { z: number | null; y: number | null; x: number | null };

export default function Calibracion() {
  const { pasos, recargar } = useDatos();
  const [stem, elegir] = usePreparado();
  const { datos: d, error } = useJSON<PreparadoDetalle>(stem ? prep(stem) : null);
  const [fondo, setFondo] = useState("compuesto");
  const [z, setZ] = useState<number | null>(null);
  const [valores, setValores] = useState<Record<string, Valor>>({});
  const [aviso, setAviso] = useState<{ tipo: "bien" | "mal"; t: string } | null>(null);
  const paso = pasos?.pasos.find((p) => p.clave === "calibracion");
  const oficiales = pasos?.oficiales ?? {};
  const detectado = d?.metadatos.voxel_detectado_um as Voxel | undefined;
  const shape = (d?.metadatos.shape as number[] | undefined) ?? [];
  const sinMetadatos = detectado && (detectado.y === null || detectado.x === null || detectado.z === null);
  const cambios = Object.fromEntries(Object.entries(valores).filter(([k, v]) => v !== oficiales[k]));
  const guardar = async () => {
    if (!window.confirm("La escala y los canales valen para los 44 preparados y para todos los pasos. ¿Guardar como oficiales? La corrida oficial no se recalcula sola.")) return;
    try {
      await enviar("/api/parametros/oficiales", { parametros: cambios }, "PUT");
      setAviso({ tipo: "bien", t: `Guardado en ${pasos?.archivo}.` });
      setValores({});
      recargar();
    } catch (e) {
      setAviso({ tipo: "mal", t: e instanceof Error ? e.message : String(e) });
    }
  };
  return (
    <div>
      <Titulo sub="La escala física y los canales son globales: se usan en todos los preparados y en todos los pasos. Acá se comparan con lo que dice cada archivo y se mira la imagen cruda.">
        Calibración y visualización
      </Titulo>
      <SelectorPreparado stem={stem} elegir={elegir} />
      {!d ? <Cargando error={error} /> : (
        <div className="grid lg:grid-cols-[minmax(0,1fr)_minmax(0,26rem)] gap-4">
          <Tarjeta titulo="Imagen cruda" extra={<BotonNapari stem={d.stem} modo="3d" />}>
            <div className="space-y-3">
              <ControlesVista fondo={fondo} setFondo={setFondo} capa={null} setCapa={() => {}} z={z} setZ={setZ} planos={shape[0] ?? 1} capas={[]} />
              <Vista stem={d.stem} fondo={fondo} z={z} />
            </div>
          </Tarjeta>
          <div className="space-y-4">
            <Tarjeta titulo="Lo que dice el archivo">
              <dl className="text-sm grid grid-cols-[auto_1fr] gap-x-3 gap-y-1 cifras">
                <dt className="text-gray-600">Ejes</dt><dd>{String(d.metadatos.axes)}</dd>
                <dt className="text-gray-600">Forma</dt><dd>{shape.join(" × ")}</dd>
                <dt className="text-gray-600">Tipo</dt><dd>{String(d.metadatos.dtype)}</dd>
                {(["z", "y", "x"] as const).map((k) => (
                  <Fragment key={k}><dt className="text-gray-600">Vóxel {k.toUpperCase()}</dt>
                  <dd>detectado {detectado?.[k] ? `${fmt(detectado[k], 4)} µm` : "—"} · oficial {fmt(oficiales[k] as number, 4)} µm</dd></Fragment>
                ))}
              </dl>
              {sinMetadatos && (
                <div className="mt-3">
                  <Aviso tipo="aviso">El archivo no trae el tamaño de vóxel: la escala oficial es un valor escrito a mano y está <strong>a confirmar</strong> contra los .lif originales.</Aviso>
                </div>
              )}
            </Tarjeta>
            {paso && (
              <Tarjeta titulo="Escala y canales oficiales">
                <Parametros paso={paso} valores={valores} cambiar={(k, v) => setValores({ ...valores, [k]: v })} />
                <div className="mt-3 flex flex-wrap gap-2">
                  <Boton onClick={guardar} disabled={!Object.keys(cambios).length}><Save size={14} aria-hidden />Guardar como oficiales</Boton>
                  <Boton secundario onClick={() => setValores({})} disabled={!Object.keys(cambios).length}>Descartar</Boton>
                </div>
                {aviso && <div className="mt-2"><Aviso tipo={aviso.tipo}>{aviso.t}</Aviso></div>}
              </Tarjeta>
            )}
          </div>
        </div>
      )}
    </div>
  );
}
