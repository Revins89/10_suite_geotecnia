# © 2026 Cristhian Guanoluisa Erazo — CGE-Suite. Todos los derechos reservados.
import streamlit as st

# <st.set_page_config> Siempre es el primer comando a usar en Streamlit 
st.set_page_config(
    page_title='CGE-Suite',
    page_icon='📐',
    layout='wide',
)

st.markdown(
    """
    <style>
        /* Reduce el espacio entre la línea de Deploy y el título */
        .block-container {
            padding-top: 2.1rem;
        }
        /* Opcional: quita el margen superior extra que trae st.title() */
        h1 {
            padding-top: 0rem !important;
            margin-top: 0rem !important;
        }
    </style>
    """,
    unsafe_allow_html=True,
)

# --- VENTANA FLOTANTE PARA DETALLES DEL MÓDULO ---
@st.dialog("Detalles del Módulo", width="large")
def mostrar_detalle_modulo(titulo, imagen, descripcion, ecuacion, estado):
    st.markdown(f"#### {titulo}")
    if imagen:
        st.image(imagen, width="stretch")
    st.markdown(descripcion)
    if ecuacion:
        st.latex(ecuacion)
    st.caption(f"Estado: **{estado}**")
    
def pagina_inicio():
    st.title("SUITE DE INGENIERÍA")
    st.caption('Desarrollado por Cristhian Guanoluisa Erazo, Ing., MSc. | v2026')
    st.markdown(
        "Bienvenido a esta colección de herramientas interactivas de libre acceso para el estudio de la mecánica de suelos, geotecnia e ingeniería sísmica."
    )

    st.markdown(r"""### Módulos disponibles:""")

    # Catálogo de módulos (agrega o edita aquí cuando sumes nuevos módulos)
    modulos = [
        {
            "titulo": "Distribución de Esfuerzos – Sección Regular",
            "resumen": "Área rectangular individual (X–Z y X–Y).",
            "imagen": "images/preview_mod1.png",  # <-- Aquí Preview
            "descripcion": (
                r"Cálculo analítico mediante la teoría elástica de **Boussinesq–Fadum** "
                r"para una carga uniformemente distribuida en un área rectangular. "
                r"Incluye visualización sincronizada de corte vertical central ($X\text{–}Z$) "
                r"y vista en planta ($X\text{–}Y$) a profundidad configurable ($Z$)."
            ),
            "ecuacion": r"\Delta\sigma_z = I_0 \cdot q_0",
            "estado": "Disponible",
        },
        {
            "titulo": "Distribución de Esfuerzos – Sección Irregular",
            "resumen": "Área irregular individual (X–Z y X–Y).",
            "imagen": "images/preview_mod2.png",  # <-- Aquí Preview
            "descripcion": (
                r"Integración analítica exacta para áreas poligonales irregulares mediante "
                r"la formulación de **Damy & Casales (1985)**, con soporte para los modelos "
                r"de **Boussinesq (1885)**, **Westergaard (1938)** y **Fröhlich (1934)** "
                r"($\chi = 2,\, 4$), permitiendo analizar el corte vertical ($X\text{–}Z$) "
                r"por el centroide y la vista en planta ($X\text{–}Y$) a profundidad $Z$."
            ),
            "ecuacion": (
                r"\Delta\sigma_z = \frac{q_0}{2\pi} \sum_{i=1}^{n} \left[ "
                r"\arctan(C_2) - \arctan(C_1) - \arctan(B_2) + \arctan(B_1) "
                r"+ \frac{B_2 - B_1}{1 + a^2} \right]_i"
            ),    
            "estado": "Disponible",
        },
        {
            "titulo": "Distribución de Esfuerzos – Superposición Bulbos",
            "resumen": "Interacción de dos áreas rectangulares.",
            "imagen": "images/preview_mod3.png",  # <-- Aquí Preview
            "descripcion": (
                r"Cálculo analítico mediante la teoría elástica de **Boussinesq–Fadum** "
                r"para la superposición de dos cargas uniformemente distribuidas en áreas "
                r"rectangulares, con análisis de interacción en el corte vertical ($X\text{–}Z$) "
                r"a separación variable ($L$)."
            ),
            "ecuacion": r"\Delta\sigma_{z,\text{total}} = \Delta\sigma_{z,1} + \Delta\sigma_{z,2}",
            "estado": "Disponible",
        },
        {
            "titulo": "Análisis MEF 2D",
            "resumen": "Suelos estratificados (próximamente).",
            "imagen": None,
            "descripcion": (
                "Módulo en preparación para el modelado y validación de transmisión de "
                "esfuerzos mediante el Método de Elementos Finitos (MEF)."
            ),
            "ecuacion": r"[K]\{u\} = \{F\}",
            "estado": "Próximamente",
        },
        {
            "titulo": "Ingeniería Sísmica",
            "resumen": "Espectros y respuesta (próximamente).",
            "imagen": None,
            "descripcion": (
                "Futuras herramientas orientadas al análisis de respuesta sísmica "
                "de sitio y parámetros dinámicos del suelo."
            ),
            "ecuacion": "",
            "estado": "Próximamente",
        },
    ]

    # --- CARRUSEL DINÁMICO PARA N MÓDULOS ---
    VISIBLES = 3
    total = len(modulos)

    if "inicio_carrusel" not in st.session_state:
        st.session_state.inicio_carrusel = 0

    max_inicio = max(0, total - VISIBLES)
    st.session_state.inicio_carrusel = min(st.session_state.inicio_carrusel, max_inicio)

    col_prev, *cols_cards, col_next = st.columns(
        [0.4] + [3] * VISIBLES + [0.4],
        vertical_alignment="center",
    )

    with col_prev:
        if st.button(
            "",
            icon=":material/chevron_left:",
            key="carrusel_prev",
            disabled=(st.session_state.inicio_carrusel == 0),
            help="Anterior",
        ):
            st.session_state.inicio_carrusel -= 1
            st.rerun()

    with col_next:
        if st.button(
            "",
            icon=":material/chevron_right:",
            key="carrusel_next",
            disabled=(st.session_state.inicio_carrusel >= max_inicio),
            help="Siguiente",
        ):
            st.session_state.inicio_carrusel += 1
            st.rerun()

    visibles = modulos[
        st.session_state.inicio_carrusel : st.session_state.inicio_carrusel + VISIBLES
    ]

    for col, mod in zip(cols_cards, visibles):
        with col:
            with st.container(border=True):
                if mod["imagen"]:
                    st.image(mod["imagen"], width="stretch")
                else:
                    st.info("Próximamente", icon=":material/construction:")

                st.markdown(f"**{mod['titulo']}**")
                st.caption(mod["resumen"])

                if st.button(
                    "Ver detalles",
                    key=f"btn_{mod['titulo']}",
                    width="stretch",
                    icon=":material/open_in_new:",
                ):
                    mostrar_detalle_modulo(
                        mod["titulo"],
                        mod["imagen"],
                        mod["descripcion"],
                        mod["ecuacion"],
                        mod["estado"],
                    )

    if total > VISIBLES:
        inicio_num = st.session_state.inicio_carrusel + 1
        fin_num = min(st.session_state.inicio_carrusel + VISIBLES, total)
        st.caption(f"Mostrando {inicio_num}–{fin_num} de {total}")

    st.divider()

    st.info(
        "Selecciona una herramienta en el menú lateral izquierdo para **comenzar**.",
        icon=":material/arrow_back:",
    )

#___PENEL NAVEGACION___
pg = st.navigation({
    "Inicio": [
        st.Page(pagina_inicio, title="Bienvenida", icon=":material/home:", default=True),
    ],
    "Distribución de Esfuerzos": [
        st.Page("pages/01_distribucion_esfuerzos.py", title="Sección Regular (Boussinesq)", icon=":material/layers:"),
        st.Page("pages/02_distribucion_esf_Damy.py", title="Sección Irregular (Damy & Casales)", icon=":material/layers:"),
        st.Page("pages/03_bulbos_de_presion.py", title="Superposición Bulbos (Boussinesq)", icon=":material/layers:"),        
    ],
    "Ayuda": [
        st.Page("pages/99_centro_ayuda.py", title="Centro de Ayuda", icon=":material/help:"),
    ],
})

st.logo(
    "images/logo.png",
    size="large",  # Opciones: "small", "medium" (por defecto), "large"
    icon_image="images/icono.png",
    icon_size=27,
)

pg.run()