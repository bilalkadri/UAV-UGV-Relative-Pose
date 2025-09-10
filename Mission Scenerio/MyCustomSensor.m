%   This class defines a template for creating a custom sensor that can be
%   used by the uavSensor in UAV Scenario. This sensor adaptor allows your
%   own sensor model be called during a UAV Scenario simulation.
%
%   To access documentation for how to define a sensor adaptor, enter the
%   following in the MATLAB command prompt:
%
%    >> doc uav.SensorAdaptor
%
%   For a concrete implementation of the same interface, see the following
%   uav.SensorAdaptor class:
%
%    >> edit uav.internal.scenario.sensor.GPSAdaptor
%
%
%   To use this custom sensor model for scenario simulation, follow the
%   steps outlined below and complete the class definition. Then, save this
%   file somewhere on the MATLAB path. You can add a folder to the path
%   using the ADDPATH function.



classdef MyCustomSensor < uav.SensorAdaptor

    %---------------------------------------------------------------------
    % Define update rate of your custom sensor. Use nan if you want
    % your sensor to update as frequent as the scenario.
    properties
        UpdateRate = nan
    end

    methods
        function obj = MyCustomSensor(sensorModel)
            %MyCustomSensor

            % Invoke the base class constructor to wrap around the sensor
            % model.
            obj@uav.SensorAdaptor(sensorModel);
        end


        function setup(obj, scene, platform) %#ok<INUSD>
            %setup

            %--------------------------------------------------------------
            % Place your code here to setup your sensor model based on
            % scenario and platform information. This method is called when
            % creating a uavSensor object that contains this custom
            % sensor adaptor.
            %--------------------------------------------------------------
        end

        function [pos, vel] = read(obj, scene, platform, sensor, t)
            %read

            % Get motion of the sensor relative to the platform reference
            % frame as position and velocity.
            motion = obj.getMotion(scene, platform, sensor, t);
            pos = motion(1:3);
            vel = motion(4:6);
            %--------------------------------------------------------------
            % Remove the lines above and replace with your code to compute
            % your sensor readings based on the scenario, platform and
            % sensor states at time t. This method is called each time the
            % sensor needs to generate a reading during simulation.
            %--------------------------------------------------------------
        end

        function reset(obj) %#ok<MANU>
            %reset

            %--------------------------------------------------------------
            % Place your code here. Use this function to reset your sensor
            % model's internal states and release any internal resources.
            % This method is called when scenario simulation restarts
            %--------------------------------------------------------------
        end

        function out = getEmptyOutputs(obj) %#ok<MANU>
            %getEmptyOutputs

            out = {nan(1,3), nan(1,3)};
            %--------------------------------------------------------------
            % Remove the line above and replace with your code to generate
            % your sensor's place holder outputs
            %--------------------------------------------------------------
        end
    end
end
