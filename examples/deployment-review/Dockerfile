FROM python:3.12-slim
WORKDIR /app
COPY app.py .
ENV APP_PORT=8080
EXPOSE 8080
USER 10001
CMD ["python", "app.py"]
