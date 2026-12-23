import streamlit as st

# <st.set_page_config> Siempre es el primer comando a usar en Streamlit 
st.set_page_config(
    page_title='CGE | Suite',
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
        st.image(imagen, use_container_width="stretch")
    st.markdown(descripcion)
    if ecuacion:
        st.latex(ecuacion)
    st.caption(f"Estado: **{estado}**")
    
def pagina_inicio():
    st.title("SUITE DE INGENIERÍA GEOTÉCNIA")
    st.caption('Desarrollado por Cristhian Guanoluisa Erazo, Ing., MSc. | v1.0 - 2026')
    #st.subheader("Desarrollado por Cristhian Guanoluisa Erazo, Ing., MSc. | v1.0 - 2026")
    st.markdown(
        "Bienvenido a esta colección de herramientas interactivas de libre acceso para el estudio de la mecánica de suelos, geotecnia e ingeniería sísmica."
    )

    st.markdown(r"""### Módulos disponibles:""")

    # Catálogo de módulos (agrega o edita aquí cuando sumes nuevos módulos)
    modulos = [
        {
            "titulo": "Distribución de Esfuerzos",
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
            "titulo": "Superposición de Bulbos",
            "resumen": "Interacción de dos áreas rectangulares.",
            "imagen": "images/preview_mod2.png",  # <-- Aquí Preview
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

    # Renderiza las 4 tarjetas en fila
    cols = st.columns(4)
    for col, mod in zip(cols, modulos):
        with col:
            with st.container(border=True):
                if mod["imagen"]:
                    st.image(mod["imagen"], use_container_width="stretch")
                else:
                    st.info("Próximamente", icon=":material/construction:")

                st.markdown(f"**{mod['titulo']}**")
                st.caption(mod["resumen"])

                if st.button(
                    "Ver detalles",
                    key=f"btn_{mod['titulo']}",
                    use_container_width="stretch",
                    icon=":material/open_in_new:",
                ):
                    mostrar_detalle_modulo(
                        mod["titulo"],
                        mod["imagen"],
                        mod["descripcion"],
                        mod["ecuacion"],
                        mod["estado"],
                    )
    
    st.divider()

    st.info(
        "**Selecciona una herramienta en el menú lateral izquierdo para comenzar.**",
        icon=":material/arrow_back:",
    )

pg = st.navigation({
    "Inicio": [
        st.Page(pagina_inicio, title="Bienvenida", icon=":material/home:", default=True),
    ],
    "Cimentaciones": [
        st.Page("pages/01_distribucion_esfuerzos.py", title="Distribución de Esfuerzos", icon=":material/layers:"),
        st.Page("pages/02_bulbos_de_presion.py", title="Superposición de Bulbos", icon=":material/layers:"),
    ],
})

st.logo(
    "images/logo.png",
    size="large",  # Opciones: "small", "medium" (por defecto), "large"
    icon_image="images/icono.png",
    icon_size=27,
)

pg.run()