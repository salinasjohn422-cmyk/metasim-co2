# MetaSim CO2 – Aplicación web

Simulador web del equilibrio y la cinética de la hidrogenación de CO2 a metanol.

## Ejecución local
1. Instalar Python 3.10+.
2. `pip install -r requirements.txt`
3. `python app.py` y abrir http://127.0.0.1:5000
   (en Windows basta con doble clic en `iniciar_windows.bat`).

## Publicación en un servidor web (Render.com, gratuito)
1. Subir esta carpeta a un repositorio de GitHub.
2. En Render: New > Web Service > conectar el repositorio.
3. Build command: `pip install -r requirements.txt`
4. Start command: `gunicorn app:app`
5. Render entrega una URL pública (https://<nombre>.onrender.com).

También funciona en PythonAnywhere (Web app > Flask > apuntar a app.py).

## Archivos
- app.py: servidor Flask (rutas y gráficos)
- motor.py: motor de cálculo (constantes, Peng-Robinson, equilibrio, reactor cinético, balance)
- templates/index.html: interfaz de usuario
