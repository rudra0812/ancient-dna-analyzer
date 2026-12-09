import unittest
from unittest.mock import patch

from app import configured_port, health_payload


class ServiceTests(unittest.TestCase):
    def test_health_payload(self):
        self.assertEqual(health_payload()["status"], "ok")

    @patch.dict("os.environ", {}, clear=True)
    def test_default_port(self):
        self.assertEqual(configured_port(), 8080)

    @patch.dict("os.environ", {"APP_PORT": "9000"})
    def test_configurable_port(self):
        self.assertEqual(configured_port(), 9000)


if __name__ == "__main__":
    unittest.main()
