import streamlit as st

# <st.set_page_config> Siempre es el primer comando a usar en Streamlit 
st.set_page_config(
    page_title='CGE | Suite de Geotecnia',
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

def pagina_inicio():
    st.title("SUITE DE INGENIERÍA GEOTÉCNIA")
    st.caption('Desarrollado por Cristhian Guanoluisa Erazo, Ing., MSc. | v1.0 - 2026')
    #st.subheader("Desarrollado por Cristhian Guanoluisa Erazo, Ing., MSc. | v1.0 - 2026")
    st.markdown(r"""
    Bienvenido a esta colección de herramientas interactivas de libre acceso para el estudio de la mecánica de suelos, geotecnia e ingeniería sísmica.

    ### Módulos disponibles:
    - **Distribución de Esfuerzos:** Cálculo vectorizado mediante la teoría elástica de Boussinesq–Fadum para una carga uniformemente distribuida en un área rectangular. Incluye visualización sincronizada de corte vertical central ($X\text{–}Z$) y vista en planta ($X\text{–}Y$) a profundidad configurable ($Z$).
    - **Superposición Bulbos de Presión:** Cálculo vectorizado mediante la teoría elástica de Boussinesq–Fadum para la superposición de dos cargas uniformemente distribuidas en áreas rectangulares, con análisis de interacción en el corte vertical ($X\text{–}Z$) a separación variable ($L$).
    """)
    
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
        st.Page("pages/02_bulbos_de_presion.py", title="Superposición Bulbos de Presión", icon=":material/layers:"),
    ],
})

st.logo(
    "images/logo.png",
    size="large",  # Opciones: "small", "medium" (por defecto), "large"
    icon_image="images/icono.png",
    icon_size=27,
)

pg.run()