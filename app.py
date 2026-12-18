import streamlit as st

# <st.set_page_config> Siempre es el primer comando a usar en Streamlit 
st.set_page_config(
    page_title='CGE | Suite de Geotecnia',
    page_icon='📐',
    layout='wide',
)

def pagina_inicio():
    st.title("CGE — Suite de Ingeniería Geotécnica")
    st.subheader("Program author Cristhian Guanoluisa Erazo, Eng., MSc. | CGE v2.0 2026")
    st.markdown("""
    Bienvenido a esta colección de herramientas interactivas de libre acceso para el análisis y diseño geotécnico.

    ### Módulos disponibles:
    * **Bulbos de Presión (Superposición):** Cálculo vectorizado mediante teoría elástica de Boussinesq/Fadum para dos plintos rectangulares.

    ---
    👈 **Selecciona una herramienta en el menú lateral izquierdo para comenzar.**
    """)

pg = st.navigation({
    "Inicio": [
        st.Page(pagina_inicio, title="Bienvenida", icon=":material/home:", default=True),
    ],
    "Cimentaciones": [
        st.Page("pages/01_Bulbos_de_Presion.py", title="Bulbos de Presión", icon=":material/layers:"),
    ],
})

st.logo(
    "images/logo_estruktem.png",
    icon_image="images/icono_estruktem.png",
    size="large"  # Opciones: "small", "medium" (por defecto), "large"
)

pg.run()