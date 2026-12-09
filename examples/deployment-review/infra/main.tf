# Review fixture only. This module declares no cloud resources.
terraform {
  required_version = ">= 1.5.0"
}

variable "image_uri" {
  description = "Container image URI for the hypothetical ECS task."
  type        = string
}

locals {
  container_definitions = [{
    name      = "sequence-analysis-demo"
    image     = var.image_uri
    essential = true
    portMappings = [{
      containerPort = 8000
      protocol      = "tcp"
    }]
    healthCheck = {
      command     = ["CMD-SHELL", "python -c \"import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/health', timeout=2)\""]
      interval    = 30
      timeout     = 5
      retries     = 3
      startPeriod = 10
    }
  }]
}

output "container_definitions" {
  description = "Illustrative ECS container configuration, not deployed."
  value       = jsonencode(local.container_definitions)
}
