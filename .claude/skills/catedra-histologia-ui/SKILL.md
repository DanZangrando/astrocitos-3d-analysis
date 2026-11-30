---
name: catedra-histologia-ui
description: "Estilo visual del Departamento de Histología y Embriología (Facultad de Medicina, UdelaR), tomado del Microscopio Virtual: colores, tipografía, barra de navegación y componentes para sus apps en Next.js."
---

# Estilo de la cátedra

Referencia: la app web del proyecto **Microscopio Virtual** (`web/`, con `components/Navbar.tsx`, `app/layout.tsx` y `data/theme.json`). Antes de construir, abrila para ver cómo queda. Logo y favicon están en `web/public/images/`.

## Identidad
- Departamento de Histología y Embriología, Facultad de Medicina, Universidad de la República.
- Se nombra en el pie de página.
- Tono sobrio y académico: la imagen de microscopía es la protagonista.

## Tokens
| Token | Valor | Uso |
|---|---|---|
| `--primary` | `#6b2885` | Barra de navegación, botones principales, barras de desplazamiento |
| `--primary-dark` | `#551e6b` | Estado hover |
| `--secondary` | `#e25b9e` | Detalles y estados destacados |
| `--accent` | `#c43c82` | Enlaces y acentos |
| `--bg` | `#ffffff` | Fondo de página |
| `--fg` | `#111827` | Texto |

En `theme.json` también hay un tema oscuro (`#0f1117`, tarjetas `#1a1c25`), pero las páginas públicas usan fondo blanco. Usá blanco por defecto. Para ver imágenes de fluorescencia, un visor oscuro dentro de la página blanca funciona mejor.

## Tipografía
- **Títulos y marca:** Montserrat, en negrita con `tracking-tight`.
- **Texto:** Inter.
- Las dos con `next/font/google`.

## Componentes
- **Barra de navegación:** fija arriba, `#6b2885`, 56 px de alto (`h-14`), borde inferior `white/15`, sombra `shadow-md` y desenfoque leve. Logo pequeño sobre blanco y nombre en Montserrat blanca. Enlaces en `white/90`, con `hover:bg-white/10` y separadores `border-white/15`. En celular, menú desplegable.
- **Contenedor:** `max-w-7xl mx-auto px-4 sm:px-6 lg:px-8`.
- **Tarjetas:** `rounded-lg` a `rounded-2xl`, con sombra `shadow-sm` y `shadow-md` al pasar el cursor.
- **Iconos:** `lucide-react`.
- **Barras de desplazamiento:** pista `#f3f4f6`, cursor `#6b2885`.
- **Animaciones:** breves, de entrada (`fadeIn` de 0,25 s). Respetá `prefers-reduced-motion`.
- **Selección de texto:** en violeta.

## Para una app de análisis
- Estado de validación con color semántico, distinto de la marca: no uses el violeta para avisar de un problema.
- Tablas densas con cifras alineadas (`tabular-nums`).
- Los canales conservan el color de la convención del proyecto, sin importar la marca.
- Contraste comprobado, y foco visible con el teclado.
